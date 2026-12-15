test_that("portfolio curvature uses profits and bad stored roots cannot hide behind calibration", {
    fit <- calibrate("logit", "bertrand", prices = c(2, 2.2, 2.5),
        shares = c(.35, .25, .20), margins = c(.40, .35, .30),
        ownerPre = LETTERS[1:3], insideSize = 100)
    result <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
    expect_silent(calcPrices(result, FALSE, isMax = TRUE))
    d <- checkEquilibrium(result, "full")
    expect_true(all(d$status == "pass"))
    expect_identical(unique(checkEquilibrium(fit)$stage), "pre")
    # At a flat Logit optimum the portfolio Hessian per potential buyer
    # is diagonal with entries alpha * s_j for its own products.
    ev <- result@slopes$alpha * calcShares(result, FALSE)
    expect_equal(d$value[d$stage == "post" & d$check == "curvature"],
                 unname(c(max(ev[1:2]), ev[3])), tolerance = 1e-5)
    # The changed utility must not be applied to the original baseline.
    quality <- simulate(fit, counterfactual(quality = c(Prod1 = .2)))
    expect_true(all(checkEquilibrium(quality, "full")$status == "pass"))
    bad <- result
    bad@pricePost[1] <- bad@pricePost[1] + .1
    expect_identical(calcDiagnostics(bad), calcDiagnostics(result))
    chk <- checkEquilibrium(bad, "full")
    expect_true(any(chk$stage == "post" & chk$check == "stationarity" & chk$status == "fail"))
    expect_true(any(chk$check == "profit_gradient" & chk$status == "fail"))
    expect_true(all(chk$status[chk$stage == "pre"] == "pass"))
    bad@pricePost[1] <- NA_real_
    expect_true(any(checkEquilibrium(bad)$status == "fail"))
    # A path containing wrapped games must check each solved post-state.
    wrapped <- fit
    wrapped@model <- bad
    path <- new("CounterfactualPath", initial = fit@model, results = list(result, wrapped))
    steps <- checkEquilibrium(path, "full")
    expect_true(any(steps$stage == "step_2" & steps$status == "fail"))
    expect_true(all(steps$status[steps$stage == "step_1"] == "pass"))
    expect_error(checkEquilibrium(result, tolerance = NA_real_), "tolerance")
})

test_that("Cournot quantity setters never receive a Bertrand curvature certificate", {
    fit <- calibrate("logit", "cournot", prices = c(2, 2.2, 2.5),
        shares = c(.35, .25, .20), margins = c(.40, .35, .30),
        ownerPre = LETTERS[1:3], insideSize = 100)
    d <- checkEquilibrium(fit, "full")
    expect_equal(sum(d$check == "stationarity" & d$status == "pass"), 3)
    expect_identical(d$status[d$check == "curvature"], "unavailable")
})

test_that("a finite synthetic residual above tolerance is never labeled verified", {
    fit <- synthetic_market(mode = "primitives", n_firms = 2,
        parameters = list(alpha = -.05), reference_price = 100, seed = 7)
    market <- fit@diagnostics$synthetic_market
    market$products$cost[1] <- market$products$cost[1] + 1
    d <- .antitrust_synthetic_diagnostics(fit, market, NULL, "primitives",
                                          fit@diagnostics$synthetic_truth)
    expect_gt(d$foc_residual, d$foc_tolerance)
    expect_identical(d$foc_status, "failed")
    expect_false(d$equilibrium_check)
})
