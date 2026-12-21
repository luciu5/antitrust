test_that("A: nested Logit calibration does not substitute nest mass for conditional share", {
  # Generate margins from own price perturbations, independent of elast().
  # Two differently sized nests have distinct scales and interleaved products.
  prices <- c(2, 2.1, 2.3, 2.5)
  nests <- c("a", "b", "a", "b")
  scales <- c(a = .45, b = .8)
  alpha <- -1.6
  meanval <- c(2.45, 2.58, 2.87, 3.4)
  shares_at <- function(p) {
    w <- exp((meanval + alpha * (p - .5)) / scales[nests])
    mass <- tapply(w, nests, sum)
    as.numeric(w / mass[nests] * mass[nests]^scales[nests] / (1 + sum(mass^scales)))
  }
  s <- shares_at(prices)
  slope <- vapply(seq_along(s), function(i) {
    h <- diag(length(s))[, i] * 1e-5
    (shares_at(prices + h)[i] - shares_at(prices - h)[i]) / 2e-5
  }, numeric(1))
  fit <- logit.nests(prices, s, margins = -s / (prices * slope),
    nests = nests, ownerPre = LETTERS[1:4], ownerPost = c("A", "A", "C", "D"),
    priceOutside = .5, constraint = FALSE, parmsStart = c(-1.5, .5, .75),
    control.slopes = list(factr = 10, ndeps = rep(1e-6, 7), maxit = 1000))
  expect_equal(unname(fit@slopes$alpha), alpha, tolerance = 1e-4)
  expect_equal(fit@slopes$sigma, scales, tolerance = 1e-4)
  expect_equal(unname(fit@slopes$meanval), meanval, tolerance = 1e-4)
})
