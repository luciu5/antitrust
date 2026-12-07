test_that("Cournot concentration counts each firm once in each market and state", {
  # Only pre/post quantities and ownership enter the concentration calculation.
  fit <- new("Cournot")
  fit@quantityPre <- cbind(A = c(1, 2, 3, 4), B = c(0, 2, 1, 2))
  fit@quantityPost <- cbind(A = c(2, 1, 4, 3), B = c(1, 2, 1, 1))
  fit@pricePre <- c(5, 10)
  fit@pricePost <- c(6, 12)
  pre <- c(1, 1, 3, 4)
  post <- c(1, 1, 1, 4)
  fit@ownerPre <- outer(pre, pre, "==") * 1
  fit@ownerPost <- outer(post, post, "==") * 1
  for (before in c(TRUE, FALSE)) {
    volume <- if (before) fit@quantityPre else fit@quantityPost
    firm <- if (before) pre else post
    firm_sales <- rowsum(volume, firm)
    expected <- colSums((100 * sweep(firm_sales, 2, colSums(volume), "/"))^2)
    expect_equal(hhi(fit, before), expected)
    expect_equal(hhi(fit, before, revenue = TRUE), expected)
  }
  # Independent control/financial interest weights for a unilateral 25% stake.
  fit@ownerPost <- diag(4)
  fit@ownerPost[1, 2] <- .25
  fit@ownerPost[2, 2] <- .75
  shares <- fit@quantityPost[, 1] / sum(fit@quantityPost[, 1])
  expected <- 1e4 * (sum(shares^2) + shares[1]*shares[2]*(1 + .25))
  expect_equal(unname(hhi(fit, FALSE)[1]), expected)
})
