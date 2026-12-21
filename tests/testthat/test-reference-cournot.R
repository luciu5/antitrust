test_that("Cournot reference firm markups recover the exact portfolio odds", {
  b <- antitrust::beer
  fit <- with(b, calibrate("logit", "cournot", prices = prices, shares = shares,
    margins = margins, ownerPre = ownerPre, labels = product, insideSize = 100))
  expect_warning(deal <- simulate(fit, counterfactual(ownership = c(BUD = "MILLER"))),
                 "reference product")
  p <- deal@pricePost
  cost <- calcMC(fit)
  a <- coef(fit)$alpha
  merged <- b$product %in% c("BUD", "MILLER", "MILLER-LITE")
  # Fitted baseline odds adjusted by the change in relative prices. Inside
  # the merged firm the shared markup cancels from price differences.
  s <- calcShares(fit)
  base <- calcPrices(fit)
  ratio <- sum((s[merged] / s[1]) *
    exp(a * ((cost[merged] - cost[1]) - (base[merged] - base[1]))))
  expect_equal(as.numeric(p[merged] - cost[merged]), rep(unname(-(1 + ratio) / a), 3),
               tolerance = 1e-8)
  expect_equal(sum(calcShares(deal, FALSE)), 1, tolerance = 1e-12)
  expect_false(any(checkEquilibrium(deal)$status == "fail"))
})
