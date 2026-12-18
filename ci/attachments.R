# Each permutation starts with a clean search path and unloaded namespaces.
args <- commandArgs(TRUE)
packages <- c("antitrust","coordination","trade","vertical")
if (length(args) < 4L) {
  orders <- function(x) if (!length(x)) list(character()) else
    do.call(c, lapply(x, function(p) lapply(orders(setdiff(x,p)), function(o) c(p,o))))
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  for (order in orders(packages)) {
    status <- system2(file.path(R.home("bin"), "Rscript"),
      c("--vanilla", shQuote(script), order, args))
    if (status != 0L) stop("Attachment failure: ", paste(order, collapse = ", "))
  }
  quit(status = 0L)
}
for (p in args[1:4]) suppressPackageStartupMessages(library(p, character.only = TRUE))
# Legacy plain constructors still follow the search path.
which_calibrate <- tail(intersect(args[1:4], c("antitrust","trade","vertical")), 1L)
stopifnot(identical(calibrate, getExportedValue(which_calibrate, "calibrate")))
if (!"--baseline" %in% args) {
  for (p in c("trade","vertical")) for (fn in c("counterfactual","combine_counterfactuals","tariff_rate"))
    stopifnot(identical(getExportedValue(p,fn), getExportedValue("antitrust",fn)))
  stopifnot(tariff_rate(.25) == .2)
  for (p in packages) for (fn in c("calibrate_model", "specify_model"))
    stopifnot(identical(getExportedValue(p, fn), getExportedValue("antitrust", fn)))

  s <- c(.15, .2)
  m <- 1 / (1 - s)
  w <- c(1, 1.2) + m
  retail <- w + c(.5, .6) + m
  base <- antitrust::model_spec("logit", "bertrand")
  linked <- vertical::model_spec("logit")
  policy <- trade::model_spec("logit", "bertrand")
  x <- calibrate_model(base, prices = retail, shares = s, margins = m/retail,
                       ownerPre = c("A","B"))
  y <- calibrate_model(linked, prices = retail, shares = s, margins = m/retail,
    ownerPre = c("A","B"), pricesUp = w, marginsUp = m/w, ownerPreUp = c("U1","U2"))
  z <- calibrate_model(policy, prices = c(.0441,.0328,.0409,.0396,.0387,.0497),
    quantities = c(.066,.172,.253,.187,.099,.223)*100,
    margins = c(.383,.5515,.5421,.5557,.4453,.3769), owner = c("A","B","C","C","D","E"))
  stopifnot(is(x,"AntitrustFit"), is(y,"VerticalFit"), is(z,"TradeFit"))
  for (fit in list(x, y, z)) {
    replay <- eval(update(fit, evaluate = FALSE))
    stopifnot(identical(class(replay), class(fit)),
              isTRUE(all.equal(replay@parameters, fit@parameters)),
              isTRUE(all.equal(calcMC(replay), calcMC(fit))))
  }
  role <- coordination::role_spec("stackelberg")
  game <- calibrate_model(role, prices = c(2,2.2,2.4,2.6), shares = c(.15,.1,.1,.08),
    ownerPre = c("A","A","B","C"), leadersPre = "A", alpha = 1.5)
  stopifnot(all(is.finite(calcPrices(game, TRUE))))
  pars <- list(alpha = -1.5, meanval = c(3,2.5,2))
  stopifnot(is(specify_model(base, prices = c(2,2.2,2.5), parameters = pars,
                             ownerPre = LETTERS[1:3]), "AntitrustFit"),
            is(specify_model(policy, prices = c(2,2.2,2.5), parameters = pars,
                             owner = LETTERS[1:3]), "TradeFit"))
  for (spec in list(role, linked))
    stopifnot(inherits(try(specify_model(spec), silent = TRUE), "try-error"))
}
for (fn in c("simulate","simulate_steps","calcPrices","checkEquilibrium",
             "validate_counterfactual","respecify","add_step")) {
  g <- getGeneric(fn, where = asNamespace("antitrust"))
  stopifnot(is(g,"genericFunction"))
  for (p in packages) if (fn %in% getNamespaceExports(p)) {
    actual <- getExportedValue(p,fn)
    stopifnot(is(actual,"genericFunction"), identical(actual@package,g@package))
  }
}
f <- antitrust::calibrate("logit","bertrand",prices=c(2,2.2,2.5),
  shares=c(.35,.25,.2),margins=c(.4,.35,.3),ownerPre=LETTERS[1:3],insideSize=100)
cf <- counterfactual(ownership=c("A","A","C"))
y <- simulate(f,cf)
stopifnot(all(is.finite(calcPrices(y,FALSE))),calcPrices(y,FALSE)[1]>2,
          all(c("pre", "post") %in% subset(checkEquilibrium(y),
              check == "stationarity" & status == "pass")$stage),
          !any(checkEquilibrium(y)$status %in% c("fail", "error")))
invisible(capture.output(summary(y)))
path <- simulate(f,add_step(cf,costs=rep(-.01,3)))
d <- checkEquilibrium(path)
stopifnot(length(path@steps)==2L,
          all(c("pre", "step_1", "step_2") %in% d$stage[d$check == "stationarity"]),
          all(d$status[d$check == "stationarity"] == "pass"))
cat(paste(args[1:4], collapse=" "), "calibrate:", which_calibrate, "\n")
