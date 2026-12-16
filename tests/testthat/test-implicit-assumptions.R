test_that("unit industry elasticity cannot silently anchor PCAIDS calibration", {
    fit <- function(demand, ...) calibrate(demand, "bertrand", prices = c(2.9, 3.4, 2.2),
        shares = c(.2, .3, .5), ownerPre = c("A", "B", "C"),
        knownElast = -3, ...)
    expect_warning(plain <- fit("pcaids"), "mktElast = -1")
    expect_equal(plain@model@mktElast, -1)
    expect_warning(fit("pcaids_nests", margins = c(.33, .36, .44),
                       nests = c("H", "L", "L")), "mktElast = -1")
})

test_that("entry discloses an unintended change in bargaining power", {
    entry <- function(power, ...) {
        fit <- suppressWarnings(calibrate("logit", "bargaining",
            prices = c(2, 2.2, 2.5), shares = c(.35, .25, .2),
            margins = c(.4, .35, .3), ownerPre = c("A", "B", "C"),
            bargpowerPre = rep(power, 3), insideSize = 100))
        e <- entrant("E1", fit@model@slopes$meanval[[1]] * .5, 1, 2, ...)
        simulate(fit, counterfactual(entry = e))
    }
    expect_warning(result <- entry(.2), "E1.*bargpower = 0.5")
    expect_equal(result@bargpowerPre[4], .5)
    expect_no_warning(entry(.5))
    expect_no_warning(entry(.2, bargpower = .5))
})
