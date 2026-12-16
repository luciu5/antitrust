# A (permanent). With one product per firm, known unconditional shares
# give analytical margins. Only conditional shares go into calibration.
test_that("ALM recovers outside mass and demand from inside shares and margins", {
  qa_skip_unless_tier("extended")
  prices <- c(2, 2.5, 3)
  inside <- c(.55, .30, .15)
  outside <- .25
  shares <- inside * (1 - outside)
  pre <- c("A", "B", "C")
  post <- c("A", "A", "C")

  alpha <- -1.5
  gamma <- 4
  power <- c(.2, .4, .6)
  logit_margins <- -1 / (alpha * prices * (1 - shares))
  ces_margins <- 1 / (gamma - (gamma - 1) * shares)
  bargaining_margins <- (1 - power) * ces_margins

  logit_fit <- logit.alm(prices, inside, logit_margins, ownerPre = pre,
                         ownerPost = post, parmsStart = c(-1, .4))
  ces_fit <- ces.alm(prices, inside, ces_margins, ownerPre = pre,
                     ownerPost = post, parmsStart = c(3, .4))
  bargaining_fit <- bargaining.ces.alm(prices, inside, bargaining_margins,
      ownerPre = pre, ownerPost = post, bargpowerPre = power, parmsStart = c(3, .4))

  check_recovery <- function(fit, margins, revenue) {
    expect_lt(abs(1 - fit@shareInside - outside), 1e-4)
    expect_equal(unname(calcShares(fit, revenue = revenue)), shares, tolerance = 1e-4)
    expect_equal(unname(calcMargins(fit)), margins, tolerance = 1e-4)
    expect_lt(max(abs(calcDiagnostics(fit)$Prices)), 1e-4)
  }
  expect_lt(abs(logit_fit@slopes$alpha - alpha), 1e-4)
  expect_lt(abs(ces_fit@slopes$gamma - gamma), 1e-4)
  expect_lt(abs(bargaining_fit@slopes$gamma - gamma), 1e-4)
  check_recovery(logit_fit, logit_margins, FALSE)
  check_recovery(ces_fit, ces_margins, TRUE)
  check_recovery(bargaining_fit, bargaining_margins, TRUE)
})

test_that("Partial margin calibration (N-1 missing margins) recovers implied margins for all products", {
  qa_skip_unless_tier("extended")
  prices <- c(2.0, 2.5, 3.0, 2.8, 2.2)
  shares <- c(0.20, 0.15, 0.15, 0.10, 0.10) # Outside share s0 = 0.30
  margins <- c(0.40, NA, NA, NA, NA)         # Only 1 margin observed
  ownerPre <- c("A", "B", "C", "D", "E")
  ownerPost <- c("A", "A", "C", "D", "E")

  fit_partial <- logit(prices = prices, shares = shares, margins = margins,
                       ownerPre = ownerPre, ownerPost = ownerPost)

  # Parameter alpha must be calibrated from single observed margin
  expect_false(is.na(fit_partial@slopes$alpha))

  # Pre-merger margins for ALL 5 products must be non-NA and valid (between 0 and 1)
  pre_margins <- calcMargins(fit_partial, preMerger = TRUE)
  expect_equal(length(pre_margins), 5)
  expect_true(all(!is.na(pre_margins)))
  expect_true(all(pre_margins > 0 & pre_margins < 1))

  # First product margin must match observed margin 0.40 exactly
  expect_equal(unname(pre_margins[1]), 0.40, tolerance = 1e-5)
})
