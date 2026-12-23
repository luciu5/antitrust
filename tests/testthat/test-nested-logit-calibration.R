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

test_that("A: nested input calibration recovers buyer FOCs and rate sensitivity", {
  prices <- c(.7, 1, .8, .9, 1.2)
  shares <- c(.19, .15, .12, .16, .08)
  nests <- c("A", "B", "A", "B", "C")
  owners <- c("one", "two", "two", "three", "four")
  sigma <- c(A = .45, B = .75, C = 1)
  alpha <- 1.6
  within <- shares / ave(shares, nests, FUN = sum)
  utility <- log(shares / within / (1 - sum(shares))) + sigma[nests] * log(within)
  shares_at <- function(p) {
    w <- exp((utility + alpha * (p - prices)) / sigma[nests])
    mass <- tapply(w, nests, sum)
    as.numeric(w / mass[nests] * mass[nests]^sigma[nests] / (1 + sum(mass^sigma)))
  }
  # Differentiate shares directly, then solve the portfolio buyer FOCs.
  h <- diag(length(prices)) * 1e-5
  jac <- sapply(seq_along(prices), function(i)
    (shares_at(prices + h[, i]) - shares_at(prices - h[, i])) / 2e-5)
  markdown <- solve(t(jac) * outer(owners, owners, "=="), shares) / prices
  fit <- calibrate("logit_nests", "bertrand", prices = prices, shares = shares,
    margins = markdown, ownerPre = owners, output = FALSE, nests = nests,
    constraint = FALSE, parmsStart = c(1, .5, .7))
  expect_equal(unname(fit@model@slopes$alpha), alpha, tolerance = 1e-4)
  expect_equal(fit@model@slopes$sigma, sigma, tolerance = 1e-4)
  expect_equal(as.numeric(calcShares(fit, revenue = FALSE)), shares, tolerance = 1e-6)
})

test_that("A: a flat-limit input nest retains the same aggregate welfare scale", {
  prices <- c(.7, .8, 1)
  shares <- c(.2, .1, .3)
  owner <- LETTERS[1:3]
  margins <- 1 / (1.5 * prices * (1 - shares))
  flat <- calibrate("logit", "bertrand", prices = prices, shares = shares,
    margins = margins, ownerPre = owner, output = FALSE, insideSize = 300)
  nested <- suppressWarnings(calibrate("logit_nests", "bertrand", prices = prices,
    shares = shares, margins = margins, ownerPre = owner, output = FALSE,
    insideSize = 300, nests = c("pair", "pair", "single")))
  expect_equal(nested@model@slopes$sigma[["pair"]], 1)
  expect_equal(nested@model@mktSize, 300 / sum(shares))
  for (combine in c(FALSE, TRUE)) {
    merger <- counterfactual(ownership = c("A", "A", "C"), combine = combine)
    expect_equal(CV(simulate(nested, merger)), CV(simulate(flat, merger)), tolerance = 1e-6)
  }
})
