test_that("valuing diverted units at prevailing prices excludes own-price revenue effects", {
  p <- c(2, 2.2, 2.5)
  s <- c(.35, .25, .20)
  market <- logit(p, s, c(.40, .35, .30), ownerPre = 1:3,
    ownerPost = c(1, 1, 3), insideSize = 100)
  units <- function(price) {
    weights <- s * exp(market@slopes$alpha * (price - p))
    weights / (1 - sum(s) + sum(weights))
  }
  diversion_from <- function(j) -sweep(t(j), 1, diag(j), "/")
  d <- diversion_from(numDeriv::jacobian(units, p))
  valued <- diversion(market, revenue = TRUE)
  expect_equal(unname(diversion(market)), d)
  expect_equal(unname(valued), d * outer(1 / p, p))
  revenue_derivative <- diversion_from(numDeriv::jacobian(function(x) x * units(x), p))
  expect_gt(abs(valued[1, 2] - revenue_derivative[1, 2]), .1)

  a <- aids(c(.2, .3, .5), c(.33, .36, .44), prices = p, ownerPre = 1:3,
    ownerPost = c(1, 1, 3), priceStart = c(.01, .02, .01))
  spending <- function(x) drop(a@shares + a@slopes %*% log(x / p))
  expect_equal(unname(diversion(a)), unname(diversion_from(numDeriv::jacobian(spending, p))))
  # A common price-index rise changes total expenditure with elasticity 1 + eta.
  quantities <- function(x) {
    budget <- exp((1 + a@mktElast) * sum(a@shares * log(x / p)))
    budget * spending(x) / x
  }
  expect_equal(unname(diversionHypoMon(a)),
    unname(diversion_from(numDeriv::jacobian(quantities, p))))
})
