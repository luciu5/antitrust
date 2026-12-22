# Baseline translations keep ownership fixed and pass observed shares
# through the common interface. Record these notices for QA while leaving
# unexpected warnings (including solver failures) visible to testthat.
.translation_value <- function(expr) {
    context <- paste(deparse(substitute(expr)), collapse = " ")
    withCallingHandlers(expr, warning = function(w) {
        msg <- conditionMessage(w)
        if (identical(msg, "'ownerPost' and 'ownerPre' are the same") ||
            (startsWith(msg, "'shares' argument is only used for BLP demand") &&
             endsWith(msg, "shares will be ignored."))) {
            qa_record_warning(context, msg)
            invokeRestart("muffleWarning")
        }
    })
}

translation_assertions <- function(source, target, target_demand,
                                    tolerance = 1e-7) {
    source_quantities <- calcQuantities(source@model, preMerger = TRUE)
    target_is_ces <- target_demand %in% c("ces", "ces_nests")
    source_shares <- if (target_demand %in% c("linear", "loglin")) {
        source_quantities / sum(source_quantities)
    } else if (target_is_ces &&
               source@spec$demand %in% c("logit", "logit_nests") &&
               source@model@priceOutside == 0) {
        inside_choice_share <- sum(calcShares(source, revenue = FALSE))
        outside_units <- sum(source_quantities) * (1 / inside_choice_share - 1)
        inside_revenue <- calcPrices(source) * source_quantities
        inside_revenue / (sum(inside_revenue) + outside_units)
    } else {
        calcShares(source@model, preMerger = TRUE,
                   revenue = target_is_ces)
    }
    target_shares <- calcShares(target@model, preMerger = TRUE,
                                revenue = target_is_ces)
    expect_equal(unname(target@model@pricePre),
                 unname(source@model@pricePre), tolerance = tolerance)
    expect_equal(unname(target_shares), unname(source_shares),
                 tolerance = tolerance)
    expect_equal(unname(calcQuantities(target@model, preMerger = TRUE)),
                 unname(source_quantities), tolerance = 10 * tolerance)

    diagnostics <- target@diagnostics$translation
    expect_true(is.list(diagnostics))
    expect_true(is.finite(diagnostics$baseline_price_discrepancy))
    expect_lte(diagnostics$baseline_price_discrepancy, tolerance)
    expect_lte(diagnostics$baseline_share_discrepancy, tolerance)
    expect_lte(diagnostics$baseline_quantity_discrepancy, 10 * tolerance)
    expect_true(is.finite(diagnostics$elasticity_rmse))
    expect_true(is.finite(diagnostics$maximum_absolute_elasticity_difference))
    invisible(target)
}

flat_logit_fit <- function(conduct = "bertrand") {
    .translation_value(specify(
        "logit", conduct, prices = c(1.8, 2, 2.2),
        shares = c(.30, .20, .10), ownerPre = c("A", "B", "C"),
        parameters = list(alpha = -2,
                          meanval = c(.6, .4, .2)),
        insideSize = 100
    ))
}

flat_ces_fit <- function(conduct = "bertrand") {
    .translation_value(specify(
        "ces", conduct, prices = c(1.8, 2, 2.2),
        shares = c(.30, .20, .10), ownerPre = c("A", "B", "C"),
        parameters = list(gamma = 1.5, shareInside = 1,
                          meanval = c(1, .8, .6)),
        insideSize = 100
    ))
}

nested_logit_fit <- function() {
    .translation_value(specify(
        "logit_nests", "bertrand", prices = c(1.8, 2, 2.2, 2.5),
        shares = rep(.25, 4), ownerPre = c("A", "B", "C", "D"),
        parameters = list(alpha = -2,
                          meanval = c(0, -.1, .2, .05),
                          sigma = c(.7, .8)),
        nests = c("N1", "N1", "N2", "N2"), insideSize = 100
    ))
}

nested_ces_fit <- function() {
    .translation_value(specify(
        "ces_nests", "bertrand", prices = c(1.8, 2, 2.2, 2.5),
        shares = rep(.25, 4), ownerPre = c("A", "B", "C", "D"),
        parameters = list(gamma = 2, shareInside = 1,
                          meanval = c(1, .6, .8, .5),
                          sigma = c(3, 4)),
        nests = c("N1", "N1", "N2", "N2"), insideSize = 200
    ))
}

test_that("flat Logit and CES translations require and use target primitives", {
    source <- flat_logit_fit()
    source_parameters <- source@parameters

    expect_error(respecify(source, demand = "ces"),
                 "requires explicit target primitive.*gamma")
    target <- .translation_value(respecify(source, demand = "ces", gamma = 2))
    translation_assertions(source, target, "ces")
    expect_s4_class(target@model, "CES")
    expect_equal(target@model@priceOutside, 1)
    expect_equal(target@observed$priceOutside, 1)
    expect_equal(as.numeric(calcShares(target)), as.numeric(calcShares(source)))
    expect_equal(target@parameters$gamma, 2, tolerance = 0)
    expect_false(isTRUE(all.equal(source@model@mcPre, target@model@mcPre)))

    reverse <- .translation_value(respecify(target, demand = "logit", alpha = -1.5))
    translation_assertions(target, reverse, "logit")
    expect_s4_class(reverse@model, "Logit")
    expect_equal(reverse@model@priceOutside, 0)
    expect_equal(reverse@observed$priceOutside, 0)
    expect_equal(as.numeric(calcShares(reverse)), as.numeric(calcShares(source)))
    expect_equal(reverse@parameters$alpha, -1.5, tolerance = 0)
    expect_equal(source@parameters, source_parameters, tolerance = 0)
})

test_that("translation keeps the outside option when an inside mean value equals its reference", {
    logit_source <- specify(
        "logit", "bertrand", prices = rep(1, 3), ownerPre = 1:3,
        parameters = list(alpha = -2, meanval = rep(2, 3)), insideSize = 100
    )
    ces_target <- respecify(logit_source, demand = "ces", gamma = 2)
    expect_equal(as.numeric(calcShares(ces_target)), rep(.25, 3))

    ces_source <- specify(
        "ces", "bertrand", prices = rep(1, 3), ownerPre = 1:3,
        parameters = list(gamma = 2, meanval = rep(1 / 7, 3), shareInside = .3),
        insideSize = 100
    )
    source_shares <- calcShares(ces_source)
    alpha <- log(source_shares[1] / (1 - sum(source_shares)))
    logit_target <- respecify(ces_source, demand = "logit", alpha = alpha)
    expect_equal(as.numeric(calcShares(logit_target)), rep(.1, 3))

    cournot_target <- respecify(logit_target, conduct = "cournot")
    expect_equal(as.numeric(calcShares(cournot_target)), rep(.1, 3))
})

test_that("demand translations retain bargaining primitives", {
    source <- .translation_value(specify(
        "logit", "bargaining", prices = c(1.8, 2, 2.2),
        shares = c(.30, .20, .10), ownerPre = c("A", "B", "C"),
        parameters = list(alpha = -2, meanval = c(.6, .4, .2)),
        insideSize = 100, bargpowerPre = c(.1, .2, .3),
        bargpowerPost = c(.4, .5, .6)
    ))
    target <- .translation_value(respecify(source, demand = "ces", gamma = 2))

    expect_equal(target@model@bargpowerPre, c(.1, .2, .3), tolerance = 0)
    expect_equal(target@model@bargpowerPost, c(.4, .5, .6), tolerance = 0)
    translation_assertions(source, target, "ces")
})

test_that("flat Logit/CES translations retain Cournot conduct", {
    source <- flat_logit_fit("cournot")
    target <- .translation_value(respecify(source, demand = "ces", gamma = 2))
    translation_assertions(source, target, "ces")
    expect_s4_class(target@model, "CESCournot")
    expect_equal(target@spec$conduct, "cournot")
})

test_that("Logit auction2nd respecification uses outside-good mean utilities", {
    source <- .translation_value(specify(
        "logit", "bertrand", prices = c(1.8, 2, 2.2),
        shares = c(.30, .20, .10), ownerPre = c("A", "B", "C"),
        parameters = list(alpha = 2, meanval = c(.6, .4, .2)),
        insideSize = 100, output = FALSE
    ))

    target <- .translation_value(respecify(source, conduct = "auction2nd"))
    expected_meanval <- log(source@model@shares) -
        log(1 - sum(source@model@shares))

    expect_equal(unname(target@parameters$meanval),
                 unname(expected_meanval), tolerance = 1e-12)
    expect_equal(target@diagnostics$transition$meanval_normalization,
                 "outside-good")
    expect_false(target@model@output)
})

test_that("Logit auction2nd respecification retains mean utilities without an outside good", {
    source <- .translation_value(specify(
        "logit", "bertrand", prices = c(1.8, 2, 2.2),
        shares = c(.40, .30, .30), ownerPre = c("A", "B", "C"),
        parameters = list(alpha = 2, meanval = c(.6, .4, .2)),
        insideSize = 100, output = FALSE
    ))

    target <- .translation_value(respecify(source, conduct = "auction2nd"))

    expect_equal(target@parameters$meanval, source@parameters$meanval,
                 tolerance = 0)
    expect_equal(target@diagnostics$transition$meanval_normalization,
                 "source")
})

test_that("auction2nd to Logit reconstructs price-dependent mean utilities", {
    shares <- c(.30, .20, .10)
    prices <- c(1.8, 2, 2.2)
    alpha <- 2
    source <- .translation_value(specify(
        "logit", "auction2nd", prices = prices,
        shares = shares, ownerPre = c("A", "B", "C"),
        parameters = list(
            alpha = alpha,
            meanval = log(shares / (1 - sum(shares)))
        ), insideSize = 100, output = FALSE
    ))

    target <- .translation_value(respecify(source, conduct = "bertrand"))
    expected_meanval <- log(shares / (1 - sum(shares))) -
        alpha * (prices - source@model@priceOutside)

    expect_equal(
        unname(calcShares(target@model, preMerger = TRUE)), shares,
        tolerance = 1e-12
    )
    expect_equal(unname(target@model@slopes$meanval),
                 unname(expected_meanval), tolerance = 1e-12)
})

test_that("nested-to-flat transitions are structural restrictions", {
    logit_source <- nested_logit_fit()
    logit_target <- .translation_value(respecify(logit_source, demand = "logit"))
    translation_assertions(logit_source, logit_target, "logit")
    expect_s4_class(logit_target@model, "Logit")
    expect_equal(logit_target@parameters$alpha,
                 logit_source@parameters$alpha, tolerance = 0)
    expect_equal(logit_target@diagnostics$translation$transition_kind,
                 "structural-restriction")

    ces_source <- nested_ces_fit()
    ces_target <- .translation_value(respecify(ces_source, demand = "ces"))
    translation_assertions(ces_source, ces_target, "ces")
    expect_s4_class(ces_target@model, "CES")
    expect_equal(ces_target@parameters$gamma,
                 ces_source@parameters$gamma, tolerance = 0)
})

test_that("nested Logit/CES translations preserve nests and derive curvature", {
    logit_source <- nested_logit_fit()
    ces_target <- .translation_value(respecify(logit_source, demand = "ces_nests", gamma = 2))
    translation_assertions(logit_source, ces_target, "ces_nests")
    expect_s4_class(ces_target@model, "CESNests")
    expect_equal(as.character(ces_target@model@nests),
                 as.character(logit_source@model@nests))
    expect_equal(unname(ces_target@parameters$sigma),
                 unname(1 + (2 - 1) / logit_source@parameters$sigma),
                 tolerance = 1e-12)

    logit_target <- .translation_value(respecify(ces_target, demand = "logit_nests", alpha = -1.5))
    translation_assertions(ces_target, logit_target, "logit_nests")
    expect_s4_class(logit_target@model, "LogitNests")
    expect_equal(as.character(logit_target@model@nests),
                 as.character(ces_target@model@nests))
    expect_equal(unname(logit_target@parameters$sigma),
                 unname((1 - 2) / (1 - ces_target@parameters$sigma)),
                 tolerance = 1e-12)
})

test_that("nested translations preserve outside substitution and nondefault prices", {
    for (outside_price in c(0, .7)) {
        source <- specify(
            "logit_nests", "bertrand", prices = c(1.8, 2, 2.2, 2.5),
            ownerPre = c("A", "B", "C", "D"),
            parameters = list(alpha = -1.5, meanval = c(2.4, 2.3, 2.4, 2.5),
                              sigma = c(.7, .8)),
            nests = c("N1", "N1", "N2", "N2"), insideSize = 100,
            priceOutside = outside_price
        )
        expect_equal(source@model@priceOutside, outside_price)
        target <- respecify(source, demand = "ces_nests", gamma = 2)
        translation_assertions(source, target, "ces_nests")
        expected_ces_price <- if (outside_price == 0) 1 else outside_price
        expect_equal(target@model@priceOutside, expected_ces_price)
        expect_equal(as.numeric(calcShares(target)), as.numeric(calcShares(source)))

        reverse <- respecify(target, demand = "logit_nests", alpha = -1.5)
        translation_assertions(target, reverse, "logit_nests")
        expect_equal(reverse@model@priceOutside, outside_price)
        expect_equal(as.numeric(calcShares(reverse)), as.numeric(calcShares(source)))
    }
})

test_that("flat-to-nested transitions require all new structural primitives", {
    prices <- c(1.8, 2, 2.2, 2.5)
    owner <- c("A", "B", "C", "D")
    nests <- c("N1", "N1", "N2", "N2")
    logit_source <- .translation_value(specify(
        "logit", "bertrand", prices = prices, shares = rep(.25, 4),
        ownerPre = owner,
        parameters = list(alpha = -2, meanval = c(.6, .4, .2, .1)),
        insideSize = 100
    ))
    expect_error(respecify(logit_source, demand = "logit_nests"),
                 "requires explicit target primitive.*nests.*sigma")
    target <- .translation_value(respecify(logit_source, demand = "logit_nests",
                        nests = nests, sigma = .7))
    translation_assertions(logit_source, target, "logit_nests")
    expect_equal(as.character(target@model@nests), nests)

    ces_source <- .translation_value(specify(
        "ces", "bertrand", prices = prices, shares = rep(.25, 4),
        ownerPre = owner,
        parameters = list(gamma = 1.5, shareInside = 1, meanval = c(1, .8, .6, .4)),
        insideSize = 100
    ))
    ces_target <- .translation_value(respecify(ces_source, demand = "ces_nests", gamma = 1.5,
                            nests = nests, sigma = 3))
    translation_assertions(ces_source, ces_target, "ces_nests")
    expect_equal(as.character(ces_target@model@nests), nests)
})

test_that("first-order Linear and LogLin translations are canonical", {
    source <- flat_logit_fit()
    linear <- .translation_value(respecify(source, demand = "linear"))
    loglin <- .translation_value(respecify(source, demand = "loglin"))
    translation_assertions(source, linear, "linear")
    translation_assertions(source, loglin, "loglin")
    expect_lte(linear@diagnostics$translation$jacobian_rmse, 1e-8)
    expect_lte(loglin@diagnostics$translation$elasticity_rmse, 1e-8)

    ces_source <- flat_ces_fit()
    ces_linear <- .translation_value(respecify(ces_source, demand = "linear"))
    translation_assertions(ces_source, ces_linear, "linear")
    expect_lte(ces_linear@diagnostics$translation$jacobian_rmse, 1e-8)

    round_trip <- .translation_value(respecify(loglin, demand = "linear"))
    translation_assertions(loglin, round_trip, "linear")
})

test_that("AIDS can be translated to tangent Linear and LogLin demand", {
    prices <- c(1.8, 2, 2.2)
    shares <- c(.4, .3, .3)
    fit <- calibrate(
        "aids", "bertrand", prices = prices, shares = shares,
        margins = c(.2, .25, .3), ownerPre = c("A", "B", "C"),
        mktElast = -1, insideSize = 100
    )
    linear <- .translation_value(respecify(fit, demand = "linear"))
    loglin <- .translation_value(respecify(fit, demand = "loglin"))
    translation_assertions(fit, linear, "linear")
    translation_assertions(fit, loglin, "loglin")
    expect_lte(linear@diagnostics$translation$jacobian_rmse, 1e-8)
    expect_lte(loglin@diagnostics$translation$elasticity_rmse, 1e-8)
})

test_that("respecification is deterministic, explicit, and non-mutating", {
    source <- flat_logit_fit()
    source_parameters <- source@parameters
    source_model <- source@model

    expect_error(respecify(source, demand = "aids"),
                 "not supported.*update")
    expect_error(respecify(source, conduct = "cournot", alpha = -1),
                 "does not accept transition-specific")
    expect_error(respecify(source, demand = "logit_nests",
                           nests = c("N1", "N1", "N2")),
                 "requires explicit target primitive.*sigma")

    target <- .translation_value(respecify(source, demand = "ces", gamma = 2))
    expect_equal(source@parameters, source_parameters, tolerance = 0)
    expect_equal(source@model, source_model, tolerance = 0)
    expect_equal(target@diagnostics$translation$required_arguments, "gamma")
    expect_false("objective" %in% names(target@diagnostics$translation))
})

test_that("translation validates CES and nested-Logit parameter domains", {
    source <- flat_logit_fit()
    expect_error(
        respecify(source, demand = "ces", gamma = .8),
        "output-market CES 'gamma' must be greater than 1"
    )
    expect_error(
        respecify(source, demand = "logit_nests",
                  nests = c("N1", "N1", "N2"), sigma = 1.2),
        "nested Logit nesting parameters.*\\(0, 1\\]"
    )

    ces_source <- flat_ces_fit()
    expect_error(
        respecify(ces_source, demand = "ces_nests",
                  gamma = 1.5,
                  nests = c("N1", "N1", "N2"), sigma = 1.5),
        "sigma_g > gamma > 1"
    )
})

test_that("respecify preserves output/input orientation and disables update", {
    output_source <- flat_logit_fit()
    output_target <- .translation_value(respecify(output_source, demand = "ces", gamma = 2))
    expect_true(output_target@model@output)
    expect_equal(output_target@diagnostics$translation$source_output,
                 output_target@diagnostics$translation$target_output)
    expect_null(output_target@diagnostics$calibration_args)
    expect_equal(output_target@diagnostics$source_calibration_args,
                 output_source@diagnostics$calibration_args)
    expect_error(update(output_target), "fit.*created by calibrate.*respecify")

    input_source <- .translation_value(specify(
        "logit", "bertrand", prices = c(1.8, 2, 2.2),
        shares = c(.30, .20, .10), ownerPre = c("A", "B", "C"),
        parameters = list(alpha = 2, meanval = c(.6, .4, .2)),
        insideSize = 100, output = FALSE
    ))
    input_target <- .translation_value(respecify(input_source, demand = "ces", gamma = -10))
    expect_false(input_target@model@output)
    expect_equal(input_target@diagnostics$translation$source_output,
                 input_target@diagnostics$translation$target_output)
})
