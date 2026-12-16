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
# Constructor masking remains intentional until the separate dispatch migration.
which_calibrate <- tail(intersect(args[1:4], c("antitrust","trade","vertical")), 1L)
stopifnot(identical(calibrate, getExportedValue(which_calibrate, "calibrate")))
if (!"--baseline" %in% args) {
  for (p in c("trade","vertical")) for (fn in c("counterfactual","combine_counterfactuals","tariff_rate"))
    stopifnot(identical(getExportedValue(p,fn), getExportedValue("antitrust",fn)))
  stopifnot(tariff_rate(.25) == .2)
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
          length(checkEquilibrium(y))>0)
invisible(capture.output(summary(y)))
path <- simulate(f,add_step(cf,costs=rep(-.01,3)))
stopifnot(length(path@steps)==2L)
cat(paste(args[1:4], collapse=" "), "calibrate:", which_calibrate, "\n")
