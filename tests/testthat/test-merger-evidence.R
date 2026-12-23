test_that("the beer merger keeps omitted volume outside and prices whole portfolios", {
  d <- inBev
  expect_equal(1 - sum(d$shares), .6206 + .0837)
  expect_equal(sum(d$shares[d$ownerPre == "InBev"]), .0608)
  parties <- d$ownerPre %in% c("Anheuser-Busch", "InBev")
  expect_equal(d$ownerPost == "InBev", parties)
  expect_equal(d$ownerPost[!parties], d$ownerPre[!parties])

  fit <- with(d, antitrust::calibrate("logit", "bertrand", prices = prices,
    shares = shares, margins = margins, ownerPre = ownerPre, labels = brand))
  result <- simulate(fit, counterfactual(ownership = d$ownerPost))
  price <- as.numeric(calcPrices(result, preMerger = FALSE))
  expect_true(all(price[parties] > d$prices[parties]))

  # Recover demand independently using the normalized slope and fixed outside
  # utility. A firm internalizes the margin on each of its own brands.
  weights <- d$shares * exp(d$prices - price)
  share <- weights / (1 - sum(d$shares) + sum(weights))
  expect_equal(as.numeric(calcShares(result, preMerger = FALSE)), share,
               tolerance = 1e-6)
  markup <- price - d$prices * (1 - d$margins)
  portfolio <- ave(share * markup, d$ownerPost, FUN = sum)
  expect_lt(max(abs(1 - markup + portfolio)), 1e-6)
})

test_that("the coal divestiture splits Triton's mines and respects loadout limits", {
  d <- archCoal
  expect_equal(sum(d$quantities), 354)
  expect_equal(sum(d$capacity), 421)
  expect_equal(d$ownerPost[match(c("North Rochelle", "Buckskin"), d$mine)],
               c("Arch", "Kiewit"))
  expect_equal(sum(d$quantities[d$ownerPost == "Arch"]), 86.5)

  # Independent Cournot conditions with linear marginal costs through zero.
  # At capacity the marginal profit can be strictly positive.
  changes <- vapply(attr(d, "elasticities"), function(e) {
    result <- with(d, antitrust::cournot(100, matrix(quantities),
      ownerPre = ownerPre, ownerPost = ownerPost, capacitiesPre = capacity,
      mktElast = e))
    q <- as.numeric(calcQuantities(result, preMerger = FALSE))
    slope <- 100 / (e * sum(d$quantities))
    price <- 100 + slope * sum(q - d$quantities)
    expect_equal(as.numeric(calcPrices(result, preMerger = FALSE)), price,
                 tolerance = 1e-6)
    baseMC <- 100 + slope * ave(d$quantities, d$ownerPre, FUN = sum)
    profitSlope <- price + slope * ave(q, d$ownerPost, FUN = sum) -
      baseMC * q / d$quantities
    expect_true(all(q > 0 & q <= d$capacity + 1e-6))
    interior <- q < d$capacity - 1e-6
    expect_lt(max(abs(profitSlope[interior])), 1e-4)
    expect_true(all(profitSlope[!interior] >= -1e-4))
    price - 100
  }, numeric(1))
  expect_gt(changes[["existingBuyers"]], changes[["includingEntry"]])
  expect_gt(changes[["includingEntry"]], 0)
})
