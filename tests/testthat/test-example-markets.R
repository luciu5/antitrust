test_that("beer preserves the share denominator and Miller's joint pricing incentive", {
  sales <- beer$prices * beer$shares
  expect_lt(max(abs(beer$revenueShares - sales / sum(sales))), .001)
  fit <- with(beer, calibrate("logit", "bertrand", prices = prices,
    shares = shares, margins = margins, ownerPre = ownerPre, labels = product))
  # With joint ownership, both Miller products have the same level markup.
  markup <- beer$prices - as.numeric(calcMC(fit))
  expect_equal(markup[3], markup[4], tolerance = 1e-6)
  result <- simulate(fit, counterfactual(ownership = beer$ownerPost))
  delta <- calcPriceDelta(result)
  expect_true(delta[1] > delta[2] && delta[2] > max(delta[3:6]))
})

test_that("one conditional dollar margin predicts the auction payment change", {
  expect_warning(fit <- with(procurement, calibrate("logit", "auction2nd",
    prices = prices, shares = shares, margins = prices - costs,
    ownerPre = ownerPre, labels = product, normIndex = 2)),
    "Negative marginal costs.*Bidder 1")
  s <- procurement$shares
  markup <- function(x) -log1p(-x) / x
  scale <- (procurement$prices[2] - procurement$costs[2]) / markup(s[2])
  result <- simulate(fit, counterfactual(ownership = procurement$ownerPost))
  joint <- s
  joint[2:3] <- sum(s[2:3])
  expected <- scale * (markup(joint) - markup(s))
  expect_equal(as.numeric(calcPriceDelta(result, levels = TRUE)), expected,
               tolerance = 1e-4)
})

# A (permanent): omitting an inside bank or normalizing away the outside
# option changes the deposit inversion and the merger incentive.
test_that("Philadelphia ownership and the outside share survive deposit inversion", {
  expect_equal(nrow(pnb), 39L)
  expect_equal(sum(pnb$quantities), 4845.345)
  expect_equal(pnb$quantities[pnb$ownerPre == "312217"], 71.872)
  expect_equal(attr(pnb, "insideSize"), sum(pnb$quantities) * 1e6)
  expect_equal(pnb$ownerPre[pnb$ownerPre != pnb$ownerPost], "889018")
  expect_equal(pnb$ownerPost[pnb$ownerPre == "889018"], "298816")
  expect_equal(pnb$prices[pnb$ownerPre == "298816"], .3511555, tolerance = 1e-6)
  expect_equal(sum(pnb$margins > 1), 32L)
  s0 <- .46362
  banks <- with(pnb, specify("blp", "bertrand", prices = prices,
    shares = (1 - s0) * quantities / sum(quantities),
    ownerPre = ownerPre, labels = bank, output = FALSE,
    parameters = list(alpha = 1, sigma = .3, sigmaNest = .9),
    integration = "provided", draws = c(-1, 1), integrationWeights = c(.5, .5)))
  deal <- simulate(banks, counterfactual(ownership = pnb$ownerPost))
  parties <- pnb$ownerPre %in% c(attr(pnb, "acquirer"), attr(pnb, "target"))
  expect_equal(1 - sum(calcShares(banks)), s0, tolerance = 1e-7)
  bp <- 100 * calcPriceDelta(deal, levels = TRUE)
  expect_setequal(unname(which(bp < -1)), which(parties))
})
