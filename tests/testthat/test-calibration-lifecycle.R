# A (permanent). Equality of prices alone misses an unnecessary second solve
# or a skipped calibration diagnostic that simply accepts observed prices.
test_that("Bertrand calibration solves the baseline once and keeps mergers independent", {
    calls <- logical()
    price_solver <- antitrust::calcPrices
    testthat::local_mocked_bindings(
        calcPrices = function(object, preMerger = TRUE, ...) {
            calls <<- c(calls, preMerger)
            price_solver(object, preMerger = preMerger, ...)
        }, .package = "antitrust")
    for (demand in c("logit", "ces")) {
        p <- c(2, 2.2, 2.5)
        s <- c(.35, .25, .2)
        m <- if (demand == "logit") 1 / (1.5 * p * (1 - s)) else 1 / (4 - 3 * s)
        inputs <- list(prices = p, shares = s, margins = m, ownerPre = c("A", "B", "C"))
        post <- c("A", "A", "C")
        calls <- logical()
        fit <- do.call(calibrate, c(list(demand, "bertrand"), inputs))
        expect_identical(calls, TRUE, info = demand)
        baseline <- fit@model@pricePre
        expect_identical(fit@model@pricePost, baseline)
        expect_identical(fit@model@mcPost, fit@model@mcPre)

        merger <- simulate(fit, post)
        unchanged <- simulate(fit, inputs$ownerPre)
        expect_identical(calls, c(TRUE, FALSE, FALSE))
        expect_equal(unchanged@pricePost, baseline, tolerance = 1e-8)
        expect_identical(fit@model@pricePost, baseline)

        calls <- logical()
        legacy <- do.call(if (demand == "logit") logit else ces,
                          c(inputs, list(ownerPost = post)))
        expect_identical(calls, c(TRUE, FALSE))
        expect_equal(baseline, legacy@pricePre, tolerance = 1e-10)
        expect_equal(merger@pricePost, legacy@pricePost, tolerance = 1e-8)
    }
})

# A (permanent). Price parity cannot detect silently replacing the requested
# aggregate-games solver with the ordinary nonlinear solver.
test_that("aggregate games dispatch survives calibration and a subsequent merger", {
    calls <- logical()
    ag_solver <- antitrust::calcPricesAG
    testthat::local_mocked_bindings(
        calcPrices = function(...) stop("unexpected nonlinear solve"),
        calcPricesAG = function(object, preMerger = TRUE, ...) {
            calls <<- c(calls, preMerger)
            ag_solver(object, preMerger = preMerger, ...)
        }, .package = "antitrust")
    fit <- calibrate("logit", "bertrand", prices = c(2, 2.2, 2.5),
                     shares = c(.35, .25, .2), margins = c(.4, .35, .3),
                     ownerPre = LETTERS[1:3], solver = "ag")
    expect_identical(calls, TRUE)
    result <- simulate(fit, c("A", "A", "C"))
    expect_identical(calls, c(TRUE, FALSE))
    expect_true(all(result@pricePost[1:2] > result@pricePre[1:2]))
})
