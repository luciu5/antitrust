test_that("HMT applies the threshold to eligible coalition products at equality", {
  market <- logit(c(2, 2.2, 2.5), c(.35, .25, .20), c(.40, .35, .30),
    ownerPre = 1:3, ownerPost = c(1, 1, 3), insideSize = 100)
  candidate <- c(3, 1)
  delta <- calcPriceDeltaHypoMon(market, candidate)
  for (year in c("2010", "2023")) {
    boundary <- if (year == "2010") delta[2] else max(delta)
    expect_true(HypoMonTest(market, candidate, ssnip = boundary, hmg = year))
    expect_false(HypoMonTest(market, candidate, ssnip = boundary + 1e-8, hmg = year))
    expect_true(HypoMonTest(market, candidate, ssnip = boundary - 1e-8, hmg = year))
  }
  expect_error(HypoMonTest(market, 3, hmg = "2010"), "merging-party")
  expect_type(HypoMonTest(market, 3, hmg = "2023"), "logical")
  expect_error(calcPricesHypoMon(market, c(1, 1)), "distinct indices")
})

test_that("signed monopsony rates maximize buyer surplus at fixed rival rates", {
  p <- c(.2, .1, .3)
  s <- c(.405, .315, .18)
  owner <- c(1, 1, 3)
  for (family in c("logit", "logit_cap")) {
    args <- list(demand = family, conduct = "bertrand", prices = p,
      parameters = list(alpha = .8, meanval = log(s / .1) - .8 * p, mktSize = 100),
      priceOutside = 0, ownerPre = 1:3, insideSize = 90, output = FALSE)
    if (family == "logit_cap") args$capacities <- c(45, 35, 20)
    fit <- do.call(specify, args)
    market <- simulate(fit, owner)
    surplus <- function(rate) {
      weights <- s * exp(.8 * (c(rate, p[3]) - p))
      sum((market@mcPre[1:2] - rate) * weights[1:2]) / (.1 + sum(weights))
    }
    rates <- calcPricesHypoMon(market, 1:2)
    expect_true(all(rates < 0))
    expect_lt(max(abs(numDeriv::grad(surplus, rates))), 1e-5)
    # A positive baseline still admits a proportion when the optimum crosses zero.
    expect_equal(unname(calcPriceDeltaHypoMon(market, 1:2)), unname(rates / p[1:2] - 1))
    if (family == "logit_cap") {
      # A sufficiently valuable first input binds its acquisition capacity.
      binding <- market
      binding@mcPre[1] <- binding@mcPre[1] + 10
      binding@pricePre[1:2] <- calcPricesHypoMon(binding, 1:2)
      volume <- binding@mktSize * calcShares(binding, TRUE, revenue = FALSE)
      expect_equal(unname(volume[1]), binding@capacitiesPre[1], tolerance = 1e-6)
      expect_lt(volume[2], binding@capacitiesPre[2])
    }
    shifted <- market
    shifted@pricePre <- shifted@pricePre + 10
    shifted@priceOutside <- shifted@priceOutside + 10
    shifted@mcPre <- shifted@mcPre + 10
    boundary <- min(calcPriceDeltaHypoMon(shifted, 1:2))
    expect_true(HypoMonTest(shifted, 1:2, ssnip = boundary))
    expect_false(HypoMonTest(shifted, 1:2, ssnip = boundary - 1e-7))
    positive <- simulate(fit, 1:3, price_domain = "positive")
    expect_true(all(calcPricesHypoMon(positive, 1:2) > 0))
    if (family == "logit_cap") {
      # In a closed market with exactly enough capacity, quantities are pinned.
      closed <- positive
      closed@normIndex <- 1
      closed@capacitiesPre <- closed@mktSize * c(.45, .35, .20)
      closed@pricePre <- calcPricesHypoMon(closed, 1:3)
      expect_true(all(closed@pricePre > 0))
      expect_equal(as.numeric(calcShares(closed)), c(.45, .35, .20))
      attr(closed, "antitrust_price_domain") <- "real"
      closed@control.equ$price_domain <- "real"
      expect_error(calcPricesHypoMon(closed, 1:3), "no finite unrestricted")
    }
    market@pricePre[1] <- 0
    expect_warning(delta <- calcPriceDeltaHypoMon(market, 1:2), "positive baseline")
    expect_true(is.na(delta[1]))
    expect_warning(passes <- HypoMonTest(market, 1:2), "positive baseline")
    expect_true(passes)
    expect_warning(unknown <- HypoMonTest(market, 1), "positive baseline")
    expect_true(is.na(unknown))
  }
})

test_that("Cournot plant coalitions and product markets use separate index ranges", {
  cap <- c(.5, .6, .7, .8)
  system <- matrix(-.25, 4, 4)
  diag(system) <- -.5 - 1 / cap
  q <- drop(solve(system, rep(-10, 4)))
  p <- 10 - .25 * sum(q)
  fit <- cournot(p, matrix(q, ncol = 1), margins = matrix(1 - q / cap / p, ncol = 1),
    ownerPre = 1:4, ownerPost = c(1, 1, 3, 4))
  expect_error(HypoMonTest(fit, 3:4, 1, hmg = "2010"), "merging-party")
  expect_true(HypoMonTest(fit, 3:4, 1, hmg = "2023", ssnip = .001))
  expect_error(calcPriceDeltaHypoMon(fit, prodIndex = 2, plantIndex = 1:2), "prodIndex")
  expect_error(calcPricesHypoMon(fit, plantIndex = 5, prodIndex = 1), "plantIndex")
  # Clone the independent, separable product markets without fitting new slopes.
  fit@quantityPre <- matrix(rep(q, 5), nrow = 4)
  fit@productsPre <- matrix(TRUE, 4, 5)
  fit@slopes <- rep(-.25, 5)
  fit@intercepts <- rep(10, 5)
  fit@demand <- rep("linear", 5)
  fit@pricePre <- rep(p, 5)
  fit@labels[[2]] <- paste0("P", 1:5)
  fit@vcfunPre <- lapply(cap, function(k) function(q) sum(q^2) / (2 * k))
  expect_true(HypoMonTest(fit, 1:2, 5, ssnip = .001, hmg = "2010"))
  fit@productsPre[1, 5] <- FALSE
  expect_error(HypoMonTest(fit, c(1, 3), 5, hmg = "2010"), "must produce")
})

test_that("CES HMT maximizes profit in physical units as total volume changes", {
  p <- c(2, 2.2, 2.5)
  w <- c(.35, .25, .2)
  fit <- ces(p, w, 1 / (3 * (1 - w) + w), ownerPre = 1:3, ownerPost = c(1, 1, 3))
  prices <- calcPricesHypoMon(fit, 1:2)
  profit <- function(candidate) {
    trial <- c(candidate, fit@pricePre[3])
    inside <- fit@slopes$meanval * trial^(1 - fit@slopes$gamma)
    quantities <- inside / (1 + sum(inside)) / trial
    sum(quantities[1:2] * (candidate - fit@mcPre[1:2]))
  }
  expect_lt(max(abs(numDeriv::grad(profit, prices))), 1e-6)
})

test_that("output Logit with infinite capacity solves the unconstrained coalition FOC", {
  p <- c(2, 2.2, 2.5)
  weights <- c(.35, .25, .2)
  fit <- specify("logit_cap", "bertrand", prices = p, ownerPre = 1:3,
    parameters = list(alpha = -1.5, meanval = log(weights / .2) + 1.5 * p,
                      mktSize = 100),
    capacities = c(40, 32, 26), priceOutside = 0, insideSize = 80)@model
  fit@capacitiesPre[] <- Inf
  rate <- calcPricesHypoMon(fit, 1:2)
  profit <- function(candidate) {
    mass <- weights * exp(-1.5 * (c(candidate, p[3]) - p))
    sum((candidate - fit@mcPre[1:2]) * mass[1:2]) / (.2 + sum(mass))
  }
  expect_lt(max(abs(numDeriv::grad(profit, rate))), 1e-6)
  # A binding capacity on product 1 affects the optimum for product 2.
  fit@capacitiesPre <- c(40, 32, 28)
  fit@mcPre[1] <- fit@mcPre[1] - 2
  fit@pricePre[1:2] <- calcPricesHypoMon(fit, 1:2)
  volume <- fit@mktSize * calcShares(fit, TRUE, revenue = FALSE)
  expect_equal(unname(volume[1]), 40, tolerance = 1e-6)
  # Optimize along the q1=40 boundary using the outside/rival fixed weight .4.
  boundary_profit <- function(p2) {
    x2 <- weights[2] * exp(-1.5 * (p2 - p[2]))
    x1 <- .4 / .6 * (.4 + x2)
    p1 <- p[1] - log(x1 / weights[1]) / 1.5
    profit(c(p1, p2))
  }
  oracle <- optimize(boundary_profit, c(2, 4), maximum = TRUE, tol = 1e-10)
  expect_equal(unname(fit@pricePre[2]), oracle$maximum, tolerance = 1e-6)
})

test_that("AIDS screens a nonconsecutive candidate at baseline costs and outside prices", {
  p <- c(2.9, 3.4, 2.2)
  fit <- aids(c(.2, .3, .5), c(.33, .36, .44), prices = p, ownerPre = 1:3,
    ownerPost = c(1, 1, 3), priceStart = c(.01, .02, .01))
  candidate <- c(3, 1)
  delta <- calcPriceDeltaHypoMon(fit, candidate)
  expect_identical(names(delta), fit@labels[candidate])
  expect_true(all(is.finite(delta)))
  expected <- calcPricesHypoMon(fit, candidate)
  fit@mcDelta <- c(-.1, 0, -.05)
  fit@priceDelta <- c(.1, .2, -.05)
  expect_equal(calcPricesHypoMon(fit, candidate), expected)
  expect_equal(unname(expected), p[candidate] * (1 + unname(delta)))
})
