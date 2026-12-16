# Run in an isolated library. With a filename, save or compare economic outputs.
set.seed(2026)
args <- commandArgs(TRUE)
cf <- antitrust::counterfactual
sim <- antitrust::simulate
record <- function(x) {
  list(prices = antitrust::calcPrices(x, FALSE),
       quantities = antitrust::calcQuantities(x, FALSE),
       costs = antitrust::calcMC(x, FALSE),
       cv = antitrust::CV(x),
       equilibrium = antitrust::checkEquilibrium(x))
}
p <- c(10, 12, 11, 9)
s <- c(.25, .20, .18, .17)
m <- c(.40, .38, .35, .25)
fit <- antitrust::calibrate("logit", "bertrand", prices = p, shares = s,
  margins = m, ownerPre = c("A", "A", "B", "C"), insideSize = 1000)
merged <- sim(fit, trade::counterfactual(ownership = c(Prod4 = "B")))
out <- list(merger = record(merged),
  grim = coordination::calcProducerSurplusGrimTrigger(merged, c(1, 3), rep(.8, 4), preMerger = FALSE))
ple <- coordination::ple(p, s, c(.4, NA, .35, .25),
  ownerPre = c("A","A","B","F"), coalitionPre = 1:3,
  ownerPost = c("A","A","B","B"), coalitionPost = 1:4, leader = "A", insideSize = 1000)
out$leadership <- coordination::calcPriceLeadershipParams(ple)$critical
roles <- list(leader = coordination::stackelberg(p, s, m, LETTERS[1:4],
  leadersPre = "A", insideSize = 1000), core = coordination::core_fringe(
    p, s, m, LETTERS[1:4], corePre = c("A","B"), insideSize = 1000))
for (id in names(roles)) {
  x <- roles[[id]]
  out[[id]] <- record(sim(x, cf(costs = rep(-.01, 4))))
  out[[paste0(id, "_duty")]] <- record(sim(trade::as_trade_fit(x), tariffPost = .1))
}
for (d in c("pcaids", "pcaids_nests")) {
  extra <- if (d == "pcaids_nests") list(margins = c(.33,.36,.44), nests = c("H","L","L")) else list()
  x <- do.call(antitrust::calibrate, c(list(d, "bertrand", prices = c(2.9,3.4,2.2),
    shares = c(.2,.3,.5), ownerPre = LETTERS[1:3], knownElast = -3, mktElast = -1), extra))
  out[[d]] <- antitrust::calcPriceDelta(sim(x, ownerPost = c("A","A","C")))
}
for (conduct in c("bargaining", "auction2nd", "bertrand")) {
  x <- antitrust::calibrate("logit", conduct, prices = c(2,2.2,2.5),
    shares = c(.35,.25,.20), margins = c(.4,.35,.3), ownerPre = LETTERS[1:3], insideSize = 100)
  change <- if (conduct == "bargaining") cf(entry = antitrust::entrant(
    "E", coef(x)$meanval[1] * .5, 1, 2, bargpower = .5)) else cf(ownership = c("A","A","C"))
  out[[conduct]] <- record(sim(x, change))
}
standard <- trade::as_trade_fit(x, tariffPre = 0)
accounting <- trade::as_trade_fit(x, tariffPre = 0, cost_basis = "effective", margin_basis = "net_revenue")
tau <- c(0,.2,0)
out$standard <- record(sim(standard, tariffPost = tau))
taxed <- sim(accounting, cf(tariff = tau))
out$accounting <- record(taxed)
out$welfare <- trade::tariff_welfare(taxed)
stopifnot(isTRUE(all.equal(unname(out$standard$prices), unname(out$accounting$prices), tolerance = 1e-6)),
  max(abs(out$standard$costs * (1 - tau) - out$accounting$costs)) < 1e-6)
path <- sim(accounting, antitrust::add_step(cf(tariff = tau), tariff = tau/2))
out$path <- record(antitrust::final_result(path))
out$quota <- record(sim(trade::as_trade_fit(x, policy = "quota"), quotaPost = c(.8,Inf,Inf)))
s <- c(.15,.20,.12,.18)
markup <- 1/(1-s)
w <- c(1,1.2,.9,1.1) + markup
p <- w + c(.5,.6,.4,.55) + markup
linked <- function(variant) vertical::calibrate("logit", prices = p, shares = s,
  margins = markup/p, ownerPre = paste0("D",1:4), pricesUp = w, marginsUp = markup/w,
  ownerPreUp = paste0("U",1:4), insideSize = 65, variant = variant)
v <- linked("standard")
for (side in c("up","down")) {
  owners <- setNames(list(c("X","X","Y","Z")), side)
  out[[paste0(side,"_merger")]] <- record(sim(v, cf(ownership = owners)))
  out[[paste0(side,"_tariff")]] <- record(sim(vertical::as_vertical_trade_fit(v),
    trade::counterfactual(tariff = setNames(list(.02), side))))
}
out$integration <- record(sim(v, cf(ownership = list(down = c("U1","U2","D3","D4")))))
out$auction <- record(sim(linked("auction2nd"), cf(costs = list(up = rep(-.01,4), down = rep(0,4)))))
if (length(args)) {
  if (file.exists(args[1])) {
    diff <- all.equal(readRDS(args[1]), out, tolerance = 1e-7)
    if (!isTRUE(diff)) stop(paste(diff, collapse = "\n"))
  } else saveRDS(out, args[1])
}
cat("Verified", length(out), "economic comparisons\n")
