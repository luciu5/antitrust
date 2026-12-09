test_that("fitted-model accessors preserve baseline results and reject unsimulated changes", {
    fit <- specify("logit", "bertrand", prices = c(2, 2.2, 2.5),
                   parameters = list(alpha = -1.2, meanval = c(.3, .1, -.2)),
                   ownerPre = c("A", "A", "B"), insideSize = 100,
                   baseline = "observed")
    expect_identical(stats::coef(fit), fit@parameters)
    guidance <- "simulate(fit, counterfactual(...))"

    for (accessor in list(calcPrices, calcMargins, calcMC, calcShares,
                          calcQuantities, calcRevenues, calcProducerSurplus,
                          elast, diversion)) {
        expect_equal(accessor(fit), accessor(fit@model, preMerger = TRUE))
        expect_error(accessor(fit, FALSE), guidance, fixed = TRUE)
    }
    for (comparison in list(calcPriceDelta, CV, upp, cmcr)) {
        expect_error(comparison(fit), guidance, fixed = TRUE)
    }

    # At unequal prices, confusing share units or transposing diversion
    # would change the implied value of sales recaptured by a merger partner.
    expect_equal(calcShares(fit, TRUE, TRUE),
                 calcShares(fit@model, preMerger = TRUE, revenue = TRUE))
    expect_equal(diversion(fit, revenue = TRUE),
                 diversion(fit@model, preMerger = TRUE, revenue = TRUE))
    expect_false(isTRUE(all.equal(diversion(fit), diversion(fit, revenue = TRUE))))
    expect_error(diversion(fit, preMerger = FALSE, revenue = TRUE), guidance,
                 fixed = TRUE)
})

test_that("capacity-auction fits preserve conditioning and bidder exposure", {
    fit <- calibrate("auction2nd_cap", "auction2nd", capacities = c(.65, .30, .05),
                     prices = c(3.89, 3.79, 3.74), margins = c(.228, .209, .197),
                     ownerPre = c("A", "B", "C"), shareInside = .67)
    expect_equal(calcPrices(fit), calcPrices(fit@model, preMerger = TRUE))
    expect_equal(calcPrices(fit, exAnte = FALSE), fit@model@pricePre)
    expect_gt(unname(calcPrices(fit, exAnte = FALSE)[1]), unname(calcPrices(fit)[1]))
    expect_equal(calcMC(fit, t = .2, exAnte = FALSE),
                 calcMC(fit@model, t = .2, preMerger = TRUE, exAnte = FALSE))
})
