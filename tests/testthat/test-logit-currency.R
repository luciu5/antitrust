test_that("Bazaarvoice's identifying margin and price effects survive currency changes", {
  # Panhans and Taragin (2022), Table 1. The single-product FOC fixes
  # alpha exactly, even when it is smaller than optimize()'s tolerance.
  prices <- c(154000, 84080, 37183)
  shares <- c(.40, .28, .32)
  run <- function(unit) {
    # Keep the equilibrium residual tolerance in the same currency.
    expect_warning(fit <- calibrate("logit", "bertrand", prices = prices / unit,
      shares = shares, margins = c(.34, NA, NA), ownerPre = 1:3,
      control.equ = list(tol = 1e-7 / unit, maxit = 1000)),
      "Negative marginal costs.*Prod3")
    expect_equal(unname(calcMargins(fit)[1]), .34, tolerance = 1e-10)
    expect_equal(unname(coef(fit)$alpha * prices[1] / unit),
                 -1 / ((1 - shares[1]) * .34), tolerance = 1e-10)
    result <- simulate(fit, counterfactual(ownership = c(1, 1, 3)))
    as.numeric(calcPriceDelta(result))
  }
  dollars <- run(1)
  expect_equal(run(.01), dollars, tolerance = 1e-6)
  expect_equal(run(1000), dollars, tolerance = 1e-6)
})

test_that("flat Logit fits weighted portfolio margins with retention and missing moments", {
  price <- c(2, 3, 4, 3)
  s <- c(.20, .10, .15, .25)
  keep <- c(.8, .9, .7, 1)
  margin <- c(.30, NA, .25, .4)
  w <- c(2, 1, 5, 0)
  # Portfolio A's retained contribution divided by 1 - its share,
  # and C's single-product contribution, give the two identifying rows.
  a <- sum(s[1:2] * keep[1:2]) / (1 - sum(s[1:2]))
  rows <- c(1, 3)
  x <- c(1 + a / keep[1], 1 / (1 - s[3])) / price[rows]
  expected <- sum(w[rows] * x^2) / sum(w[rows] * x * margin[rows])
  fit <- calibrate("logit", "bertrand", prices = price, shares = s,
                   margins = margin, ownerPre = c("A", "A", "C", "D"),
                   weights = w, revenueRetentionPre = keep)
  expect_equal(unname(coef(fit)$alpha), -expected, tolerance = 1e-12)
})

test_that("flat Logit input calibration needs a finite informative proportional markdown", {
  fit <- function(p, margins, weights = rep(1, 3)) {
    calibrate("logit", "bertrand", prices = p, shares = c(.3, .2, .1),
              margins = margins, weights = weights, ownerPre = 1:3, output = FALSE)
  }
  baseline <- fit(c(.5, .2, .3), c(2, NA, NA))
  expect_equal(unname(coef(baseline)$alpha), 1 / (.5 * 2 * .7), tolerance = 1e-12)
  expect_error(fit(c(.5, .2, .3), c(0, NA, NA)), "finite Logit price coefficient")
  expect_error(fit(c(.5, .2, .3), c(2, NA, NA), c(0, 1, 1)), "positive weights")
  expect_error(fit(c(0, .2, .3), c(2, NA, NA)), "nonzero prices")
  expect_error(fit(c(-.5, .2, .3), c(2, NA, NA)), "prices.*positive")
  expect_error(fit(c(.5, .2, .3), rep(NA_real_, 3)), "one margin")

  # A zero rate without a margin supplies no moment to the slope fit.
  model <- baseline@model
  model@prices[2] <- 0
  expect_equal(calcSlopes(model)@slopes$alpha, model@slopes$alpha)
  model@prices[1] <- -.5
  expect_error(calcSlopes(model), "required sign")
})
