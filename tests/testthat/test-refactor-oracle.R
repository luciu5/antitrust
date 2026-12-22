# A (permanent). Anchor two independent supply implementations. The old
# snapshots included the unit-dependent scalar search and raw loss search.
# Check the updated solutions against the pricing and quantity FOCs below.

refactor_oracle_market <- function(conduct) {
    args <- list(
        prices = c(2, 2.2, 2.5),
        shares = c(.35, .25, .20),
        margins = c(.40, .35, .30),
        ownerPre = c("A", "B", "C"),
        ownerPost = c("A", "A", "C")
    )
    if (identical(conduct, "bertrand")) {
        do.call(logit, args)
    } else {
        do.call(logit.cournot, args)
    }
}

# C (legacy trap): the recorded UPP used proportional margins without
# cross-price conversion. For a merger of two single-product sellers the
# added profit derivative is the partner's level margin times ds_j/dp_i.
oracle_logit_price_pressure <- function(fit) {
    weight <- exp(fit@slopes$meanval + fit@slopes$alpha * (fit@pricePre - fit@priceOutside))
    share <- weight / (1 + sum(weight))
    -unname(fit@slopes$alpha) * prod(share[1:2]) * unname((fit@pricePre - fit@mcPre)[2:1])
}

test_that("Logit-Bertrand calibration and simulation stay consistent", {
    fit <- qa_value(refactor_oracle_market("bertrand"), "Phase 0 Logit Bertrand")

    expect_s4_class(fit, "Logit")
    x <- 1 / (c(2, 2.2, 2.5) * (1 - c(.35, .25, .20)))
    expect_equal(unname(fit@slopes$alpha),
                 -sum(x^2) / sum(x * c(.40, .35, .30)), tolerance = 1e-12)
    s <- unname(calcShares(fit, FALSE))
    firm <- c(sum(s[1:2]), sum(s[1:2]), s[3])
    expect_equal(unname(fit@pricePost - fit@mcPre),
                 -1 / (unname(fit@slopes$alpha) * (1 - firm)), tolerance = 1e-8)
    expect_equal(unname(fit@slopes$alpha), -1.80501796214342, tolerance = 1e-10)
    expect_equal(unname(fit@slopes$meanval),
                 c(4.16965171222226, 4.19418306802973, 4.51254490535855),
                 tolerance = 1e-10)
    expect_equal(unname(fit@mcPre),
                 c(1.14767521945618, 1.46131852352869, 1.80748611580815),
                 tolerance = 1e-10)
    expect_equal(unname(fit@pricePre), c(2, 2.2, 2.5), tolerance = 1e-12)
    expect_equal(unname(fit@pricePost),
                 c(2.22868086753979, 2.5423241716123, 2.54263245580611),
                 tolerance = 1e-10)
    expect_equal(unname(calcShares(fit, FALSE)),
                 c(0.308192520661549, 0.179311445518731, 0.246393436039781),
                 tolerance = 1e-10)
    expect_equal(unname(calcMargins(fit, FALSE)),
                 c(0.485042818003937, 0.425203701594594, 0.28912804066449),
                 tolerance = 1e-10)
    expect_equal(unname(elast(fit, TRUE)), matrix(c(
        -2.34652335078645, 1.26351257350039, 1.26351257350039,
        0.992759879178881, -2.97827963753664, 0.992759879178881,
        0.902508981071709, 0.902508981071709, -3.61003592428684
    ), 3), tolerance = 1e-10)
    expect_equal(unname(diversion(fit, TRUE)), matrix(c(
        -1, .466666666666667, .4375,
        .384615384615385, -1, .3125,
        .307692307692308, .266666666666667, -1
    ), 3), tolerance = 1e-10)
    expect_equal(unname(upp(fit)), oracle_logit_price_pressure(fit),
                 tolerance = 1e-10)
    expect_equal(unname(cmcr(fit)), c(46.4158307863703, 44.2303496127348),
                 tolerance = 1e-9)
    expect_equal(CV(fit), 0.158205945756223, tolerance = 1e-10)
})

test_that("Logit-Cournot calibration and simulation stay consistent", {
    fit <- qa_value(refactor_oracle_market("cournot"), "Phase 0 Logit Cournot")

    expect_s4_class(fit, "LogitCournot")
    s <- unname(calcShares(fit, FALSE))
    inverse <- solve(unname(fit@slopes$alpha) * (diag(s) - tcrossprod(s)))
    expected <- -(inverse * outer(c(1, 1, 2), c(1, 1, 2), "==")) %*% s
    expect_equal(unname(fit@pricePost - fit@mcPre), as.numeric(expected),
                 tolerance = 1e-8)
    expect_equal(unname(fit@slopes$alpha), -2.89946878236149, tolerance = 1e-10)
    expect_equal(unname(fit@slopes$meanval),
                 c(6.23559238118403, 6.53295091172688, 7.19747936224524),
                 tolerance = 1e-10)
    expect_equal(unname(fit@mcPre),
                 c(1.12138326120468, 1.45274918993233, 1.82743001670765),
                 tolerance = 1e-10)
    expect_equal(unname(fit@pricePre), c(2, 2.2, 2.5), tolerance = 1e-12)
    expect_equal(unname(fit@pricePost),
                 c(2.08970901365468, 2.42107494238233, 2.5),
                 tolerance = 1e-10)
    expect_equal(unname(calcShares(fit, TRUE)),
                 c(0.331783783374273, 0.250121869211919, 0.203697508460488),
                 tolerance = 1e-10)
    expect_equal(unname(calcShares(fit, FALSE)),
                 c(0.31750311649807, 0.163540554393608, 0.252837934530934),
                 tolerance = 1e-10)
    expect_equal(unname(calcMargins(fit, FALSE)),
                 c(0.463378272359888, 0.399956951158794, 0.269027993316942),
                 tolerance = 1e-10)
    expect_equal(unname(elast(fit, TRUE)), matrix(c(
        -3.874944119948, 1.92399344477499, 1.92399344477499,
        1.5954852134449, -4.78334610775039, 1.5954852134449,
        1.476536417065, 1.476536417065, -5.77213553883873
    ), 3), tolerance = 1e-10)
    expect_equal(unname(upp(fit)), oracle_logit_price_pressure(fit),
                 tolerance = 1e-10)
    expect_equal(unname(cmcr(fit)), c(35.8806896098396, 36.7390310533961),
                 tolerance = 1e-9)
    expect_equal(CV(fit), 0.074535245238114, tolerance = 1e-10)
})
