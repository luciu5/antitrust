# A (permanent). In the Altria/JUUL and Bunge/Viterra auction runs, the
# optimizer converged but a fresh contraction exhausted its iteration limit.
# Reproduce that failure without a full search over extreme coefficients.
test_that("BLP auction finalization retries the selected fit with a warm contraction", {
    contract <- antitrust:::.blp_contract
    fail_warm <- FALSE
    testthat::local_mocked_bindings(
        .blp_contract = function(..., initial = NULL, phase = NULL) {
            if (identical(phase, "final") && (is.null(initial) || fail_warm)) {
                return(list(converged = FALSE))
            }
            contract(..., initial = initial, phase = phase)
        }, .package = "antitrust")

    shares <- c(.2, .3, .1)
    margins <- -log1p(-shares) / (3 * shares)
    fit_auction <- function() {
        calibrate("blp", "auction2nd", prices = rep(1, 3), shares = shares,
                  margins = margins, ownerPre = 1:3, s0 = .4,
                  integration = "provided", draws = 0, integrationWeights = 1)
    }
    fit <- fit_auction()
    expect_true(fit@diagnostics$contraction$converged)
    expect_equal(as.numeric(fit@diagnostics$contraction$predicted), shares,
                 tolerance = 1e-8)
    expect_equal(as.numeric(calcMargins(fit@model, level = FALSE)), margins,
                 tolerance = 1e-5)
    expect_equal(fit@diagnostics$performance$metrics$warm_contractions_final, 1)

    fail_warm <- TRUE
    expect_error(fit_auction(), "BLP calibration could not reproduce a valid fit")
})
