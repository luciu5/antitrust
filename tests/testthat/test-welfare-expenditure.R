test_that("BLP compensation follows the fitted choice set for every weighted draw", {
  p <- c(2, 2.2, 2.5)
  for (outside in c(0, .2)) {
    fit <- specify("blp", "bertrand", prices = p, ownerPre = 1:3,
      s0 = if (outside == 0) 0 else NULL, insideSize = 100, parameters = list(alpha = -1.5,
        sigma = .2, draws = c(-1, 1), drawWeights = c(.25, .75),
        meanval = c(.2, .1, -.1)))@model
    fit@pricePost <- fit@pricePre + .10
    if (outside == 0) expect_equal(CV(fit), 10, tolerance = 1e-10)
    # Exclude a product from each state, even if it still has a finite price.
    attr(fit, "antitrust_subset_pre") <- c(TRUE, TRUE, FALSE)
    fit@subset <- c(TRUE, FALSE, TRUE)
    fit@slopes$sigmaNest <- .7
    draw_cv <- function(a) {
      inclusive <- function(price, keep) {
        u <- (fit@slopes$meanval + a * (price - fit@priceOutside))[keep]
        log(as.numeric(outside > 0) + sum(exp(u / .7))^.7)
      }
      (inclusive(fit@pricePost, fit@subset) -
        inclusive(fit@pricePre, c(TRUE, TRUE, FALSE))) / a
    }
    expected <- sum(c(.25, .75) * vapply(fit@slopes$alphas, draw_cv, numeric(1)))
    expect_equal(CV(fit), fit@mktSize * expected, tolerance = 1e-10)
  }
})

test_that("CES compensation purchases baseline utility at new prices", {
  p <- c(2, 2.2, 2.5)
  w <- c(.35, .25, .20)
  flat <- ces(p, w, 1 / (3 * (1 - w) + w), ownerPre = 1:3,
    ownerPost = c(1, 1, 3), insideSize = 100, priceOutside = 1.2)
  expect_warning(nested <- ces.nests(p, w, c(.40, .35, .30), ownerPre = 1:3,
    ownerPost = c(1, 1, 3), nests = c(1, 1, 2), parmsStart = c(2, 4),
    insideSize = 100, priceOutside = 1.2), "stored as 0")
  expect_equal(unname(nested@slopes$sigma[2]), 0)
  expect_equal(calcShares(nested, revenue = TRUE), w, tolerance = 1e-7)
  for (fit in list(flat, nested)) {
    # Shephard's lemma is independent of the package's CV formula.
    gradient <- numDeriv::grad(function(prices) {
      fit@pricePost <- prices
      CV(fit)
    }, fit@pricePre)
    expect_equal(gradient, as.numeric(calcQuantities(fit)), tolerance = 1e-7)
    fit@pricePost <- fit@pricePre * c(1.2, .9, 1.1)
    ratio <- fit@pricePost / fit@pricePre
    power <- unname(1 - fit@slopes$gamma)
    # Build cost-of-living relatives from baseline budget shares.
    weights <- calcShares(fit, revenue = TRUE)
    if (is(fit, "CESNests")) {
      groups <- split(seq_along(weights), fit@nests)
      ratio <- vapply(seq_along(groups), function(g) {
        i <- groups[[g]]
        k <- 1 - fit@slopes$sigma[g]
        weighted.mean(ratio[i]^k, weights[i])^(1 / k)
      }, numeric(1))
      weights <- vapply(groups, function(i) sum(weights[i]), numeric(1))
    }
    index <- (1 - sum(weights) + sum(weights * ratio^power))^(1 / power)
    expect_equal(CV(fit), 125 * (index - 1), tolerance = 1e-9)
    fit@mktSize <- NA_real_
    expect_warning(percent <- CV(fit), "percentage")
    expect_equal(percent, 100 * (index - 1))
  }
  # With equal substitution elasticities, nesting cannot affect the index.
  nested@slopes$sigma[] <- flat@slopes$gamma
  nested@slopes$gamma <- flat@slopes$gamma
  nested@slopes$meanval <- flat@slopes$meanval
  nested@pricePre <- flat@pricePre
  nested@pricePost <- flat@pricePost
  expect_equal(CV(nested), CV(flat))
})

test_that("quality welfare equals the equivalent price change at fixed prices", {
  # Holding prices fixed isolates the direct welfare gain. A 10% increase
  # in the first choice weight can also be implemented by changing its price.
  for (demand in c("logit_nests", "ces_nests", "blp")) {
    fit <- if (demand == "blp") {
      specify("blp", "bertrand", prices = c(1.5, 1.8, 2.1), shares = c(.30, .25, .15),
        ownerPre = LETTERS[1:3], labels = LETTERS[1:3], insideSize = 100,
        parameters = list(alphaMean = -1.2, sigma = 0, sigmaNest = .5,
          meanval = c(.5, .2, -.1), integration = "provided",
          draws = c(-1, 0, 1), drawWeights = c(.25, .5, .25)))
    } else {
      suppressWarnings(calibrate(demand, "bertrand", prices = c(2, 2.2, 2.5),
        shares = c(.35, .25, .2), margins = c(.4, .35, .3), ownerPre = LETTERS[1:3],
        labels = LETTERS[1:3], nests = c("N1", "N1", "N2"), insideSize = 100,
        parmsStart = if (demand == "ces_nests") c(2, 4) else c(-1.5, .7)))
    }
    quality <- simulate(fit, counterfactual(quality = c(A = .1)))
    quality@pricePost <- quality@pricePre
    price <- fit@model
    price@pricePost <- price@pricePre
    s <- price@slopes
    price@pricePost[1] <- switch(demand,
      ces_nests = price@pricePre[1] * 1.1^(1 / (1 - s$sigma[1])),
      logit_nests = price@pricePre[1] + s$sigma[1] * log1p(.1) / s$alpha,
      blp = price@pricePre[1] + .5 * log1p(.1) / -1.2)
    expect_lt(CV(price), 0)
    expect_equal(CV(quality), CV(price), tolerance = 1e-8, info = demand)
  }
})
