# The elasticity and one portfolio markup exactly identify flat ALM. A
# currency change must preserve both merger comparisons, including entry.
test_that("wireless ALM recovers the independent anchor and both DISH comparisons", {
  d <- mobileWireless
  j <- match("TMobile", d$product)
  k <- match("Sprint", d$product)
  b <- 0.3 / weighted.mean(d$prices, d$shares)
  a <- (1 / (d$prices[j] * d$margins[j]) - b * d$shares[j]) / (1 - d$shares[j])
  outside <- b / a
  reference <- with(d, specify("logit", "bertrand", prices = prices,
    ownerPre = ownerPre, labels = product, parameters = list(alpha = -a,
      meanval = log(shares * (1 - outside) / outside) + a * prices)))
  scenarios <- function(fit) {
    dish <- entrant("DISH", meanval = coef(fit)$meanval[k], cost = calcMC(fit)[k])
    entry <- simulate(fit, counterfactual(entry = dish))
    both <- simulate(fit, counterfactual(ownership = c(Sprint = "TMobile"), entry = dish))
    cbind(entry = calcPrices(entry, FALSE), both = calcPrices(both, FALSE))
  }
  oracle <- scenarios(reference)
  for (unit in c(1, 100)) {
    fit <- with(d, calibrate("logit", "bertrand", variant = "alm", prices = unit * prices,
      shares = shares, ownerPre = ownerPre, labels = product,
      margins = ifelse(product == "TMobile", margins, NA_real_), mktElast = -.3))
    expect_equal(unname(unit * coef(fit)$alpha), -a, tolerance = 1e-11)
    expect_equal(unname(1 - sum(calcShares(fit))), outside, tolerance = 1e-11)
    expect_equal(scenarios(fit) / unit, oracle, tolerance = 1e-7)
  }
})

test_that("a multiproduct anchor uses the whole portfolio on either market side", {
  p <- c(9, 10, 12)
  s <- c(.3, .2, .5)
  outside <- .25
  slope <- .4
  margin <- 1 / (p[1] * slope * (1 - sum(s[1:2]) * (1 - outside)))
  for (output in c(TRUE, FALSE)) {
    alpha <- if (output) -slope else slope
    for (unit in c(1, 100)) {
      fit <- calibrate("logit", "bertrand", variant = "alm", output = output,
        prices = p * unit, priceOutside = unit, shares = s, ownerPre = c("A", "A", "B"),
        margins = c(margin, NA, NA), mktElast = alpha * weighted.mean(p, s) * outside)
      expect_equal(unname(coef(fit)$alpha * unit), alpha, tolerance = 1e-10)
      expect_equal(1 - sum(calcShares(fit)), outside, tolerance = 1e-10)
    }
  }
})

test_that("weighted flat ALM fits with partial ownership are currency invariant", {
  p <- c(8, 10, 12)
  s <- c(.35, .25, .40)
  ownership <- diag(3)
  ownership[1, 2] <- .4
  ownership[2, 2] <- .6
  # Independent pricing FOCs at a known slope and outside share. The
  # asymmetric stake makes the single-product anchor formula invalid.
  alpha <- -.5
  outside <- .2
  q <- (1 - outside) * s
  jacobian <- alpha * (diag(q) - tcrossprod(q))
  markup <- drop(solve(ownership * jacobian, -diag(ownership) * q))
  margins <- markup / p
  w <- c(1, 2, 1)
  elasticity <- alpha * weighted.mean(p, s * w) * outside
  fit_at <- function(unit, m, elasticity) {
    calibrate("logit", "bertrand", variant = "alm", prices = unit * p,
      shares = s, margins = m, ownerPre = ownership, weights = w,
      priceOutside = unit, mktElast = elasticity)
  }
  for (unit in c(1, 100)) {
    for (known in c(TRUE, FALSE)) {
      # One informative margin plus elasticity, or several margins alone.
      fit <- if (known) fit_at(unit, c(margins[1], NA, NA), elasticity) else
        fit_at(unit, margins, NA_real_)
      expect_equal(unname(coef(fit)$alpha * unit), alpha, tolerance = 2e-5)
      expect_equal(1 - sum(calcShares(fit)), outside, tolerance = 2e-5)
    }
  }
  # Inconsistent moments force a genuine least-squares compromise. Compare
  # fitted margins and merger effects even though there is no exact fit.
  noisy <- margins + c(.01, -.015, .008)
  summarize <- function(unit) {
    fit <- fit_at(unit, noisy, elasticity)
    merger <- simulate(fit, counterfactual(ownership = c("AB", "AB", "C")))
    c(unit * coef(fit)$alpha, 1 - sum(calcShares(fit)), calcMargins(fit),
      calcPriceDelta(merger))
  }
  expect_equal(summarize(100), summarize(1), tolerance = 1e-6)
})

test_that("legacy ALM weights and zero-weight observations preserve the fitted moments", {
  s <- c(.25, .4, .35)
  p <- c(10, 12, 11)
  m <- c(.4, NA, NA)
  shared <- logit.alm(p, s, m, 1:3, c(1, 1, 3), mktElast = -.3)
  legacy <- bertrand.alm("logit", p, s, m, 1:3, c(1, 1, 3), mktElast = -.3)
  expect_equal(legacy@slopes, shared@slopes)
  expect_equal(legacy@shareInside, shared@shareInside)

  ignore_first <- function(margin) {
    logit.alm(p, s, c(margin, .35, .27), 1:3, c(1, 1, 3),
              weights = c(0, 1, 1), mktElast = -.3)
  }
  zero <- ignore_first(0)
  absent <- ignore_first(NA_real_)
  expect_equal(zero@shareInside, absent@shareInside, tolerance = 1e-6)
  expect_equal(zero@slopes$alpha, absent@slopes$alpha, tolerance = 1e-6)
})
