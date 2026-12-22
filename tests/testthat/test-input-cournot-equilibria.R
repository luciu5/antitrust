test_that("logit Cournot tolerates extreme trial slopes for bank markdowns", {
  # The line search tries a slope that rounds the outside share to zero.
  fit <- calibrate(demand = "logit", conduct = "cournot", output = FALSE,
                   prices = c(1, 4), shares = c(.1, .2),
                   margins = c(3, .3), ownerPre = 1:2)
  alpha <- unname(fit@parameters$alpha)
  expect_true(is.finite(alpha) && alpha > 0)
  model <- fit@model
  s <- calcShares(model)
  # Starting values fit shares and only the first markdown. Ensure the
  # optimizer backs away from the invalid trial and improves on that fit.
  observed <- c(3, 4 * .3)
  outside <- 1 - sum(model@shares)
  initial_alpha <- (1 + model@shares[1] / outside) / observed[1]
  initial <- (1 + model@shares / outside) / initial_alpha
  expect_lt(sum((model@mcPre - model@pricePre - observed)^2),
            sum((initial - observed)^2))
  jacobian <- alpha * (diag(s) - tcrossprod(s))
  expect_equal(unname(model@mcPre - model@pricePre),
               unname(diag(solve(jacobian)) * s), tolerance = 1e-6)
})

test_that("Logit Cournot rejects a terminal penalty even if the optimizer converges", {
  # The bounded starting utilities imply a zero outside probability.
  expect_error(calibrate(demand = "logit", conduct = "cournot", output = FALSE,
                         prices = c(1, 4), shares = c(.1, .2),
                         margins = c(.05, .3), ownerPre = 1:2),
               "valid probabilities and finite moments")
})

test_that("CES Cournot uses the current inverse quantity Jacobian and market side", {
  prices <- c(1.1, 1.3, 1.5)
  shares <- c(.14, .11, .15)
  # With expenditure normalized to one, q = s / p.
  inverse <- function(p, s, gamma) {
    jacobian <- diag(1 / p) %*%
      (-gamma * diag(s) + (gamma - 1) * tcrossprod(s)) %*% diag(1 / p)
    solve(jacobian)
  }
  for (gamma in c(-4, 4)) {
    margins <- -sign(gamma) * diag(inverse(prices, shares, gamma)) *
      shares / prices^2
    fit <- calibrate(demand = "ces", conduct = "cournot", output = gamma > 0,
                     prices = prices, shares = shares, margins = margins,
                     ownerPre = 1:3)
    expect_equal(unname(fit@parameters$gamma), gamma, tolerance = 1e-4)
    model <- simulate(fit, counterfactual(ownership = c(1, 1, 3)))
    for (pre in c(TRUE, FALSE)) {
      p <- if (pre) model@pricePre else model@pricePost
      mc <- if (pre) model@mcPre else model@mcPost
      owner <- if (pre) model@ownerPre else model@ownerPost
      s <- calcShares(model, pre, revenue = TRUE)
      expected <- (owner * t(inverse(p, s, model@slopes$gamma))) %*% (s / p)
      expect_equal(unname(mc - p), as.numeric(expected), tolerance = 1e-6)
    }
  }
})
