pilot_nested <- function(sigma, p = rep(3, 3), meanval = rep(3, 3)) {
    specify("logit_nests", "bertrand", p,
            list(alpha = -1, meanval = meanval, sigma = sigma),
            LETTERS[1:3], nests = c("B", "B", "A"), priceOutside = 0)
}

test_that("permuting named scales cannot transfer within-nest substitution to a singleton", {
    target <- c(sqrt(.5), sqrt(.5), 1) / (2 + sqrt(2))
    for (z in list(c(A = 1, B = .5), c(B = .5, A = 1), c(.5, 1))) {
        f <- pilot_nested(z)
        expect_equal(as.numeric(calcShares(f)), target)
        expect_equal(f@model@slopes$sigma, c(B = .5, A = 1))
    }
    for (bad in list(c(A = 1, A = .5), c(A = 1, C = .5), c(A = .5),
                     c(A = .5, 1), setNames(c(.5, 1), c(NA, "B"))))
        expect_error(pilot_nested(bad), "each nest")
    f <- specify("ces_nests", "bertrand", rep(3, 3),
                 list(gamma = 2, meanval = rep(1, 3), shareInside = 1,
                      sigma = c(A = 3, B = 4)), LETTERS[1:3], nests = c("B", "B", "A"))
    expect_equal(f@model@slopes$sigma, c(B = 4, A = 3))
    expect_equal(as.numeric(calcShares(f, revenue = TRUE)),
                 c(rep(2^(1/3)/2, 2), 1) / (1 + 2^(1/3)))
})

test_that("aggregate nested Logit elasticity tracks a uniform price shock on active sales", {
    expect_equal(elast(pilot_nested(1), market = TRUE), -.75)
    f <- pilot_nested(c(.5, 1), c(2, 3, 4))
    m <- f@model
    demand <- function(t) {
        m@pricePre <- m@pricePre * exp(t)
        log(sum(calcShares(m)))
    }
    expect_equal(elast(f, market = TRUE), (demand(1e-5) - demand(-1e-5)) / 2e-5)
    expect_equal(elast(f, market = TRUE), weighted.mean(rowSums(elast(f)), calcShares(f)))
    expect_equal(elast(pilot_nested(.7, meanval = c(0, .1, .2)), market = TRUE), 0,
                 tolerance = 1e-12)
    entered <- simulate(f, counterfactual(entry = entrant("E", meanval = 2, cost = 1,
                                                          priceStart = 2, nest = "B")))
    expect_equal(entered@slopes$sigma, c(B = .5, A = 1))
    expect_equal(elast(entered, TRUE, market = TRUE), elast(f, market = TRUE))
    exited <- simulate(f, counterfactual(exit = 3L))
    s <- calcShares(exited, FALSE)[1:2]
    expect_equal(elast(exited, FALSE, market = TRUE),
                 -(1 - sum(s)) * weighted.mean(exited@pricePost[1:2], s))
})

test_that("CES diagnostics distinguish expenditure fit, misspecification and absent observations", {
    fit <- calibrate("ces", "bertrand", prices = c(2, 1), shares = c(.5, .5),
                     margins = c(.34, NA), ownerPre = 1:2, normIndex = 1)
    expect_equal(calcDiagnostics(fit)[, "Shares"], c(0, 0), tolerance = 1e-6)
    fit@model@shares <- c(.6, .4)
    expect_equal(calcDiagnostics(fit)[, "Shares"], c(-20, 20), tolerance = 1e-6)
    f <- specify("ces", "bertrand", c(2, 1),
                 list(gamma = 3, meanval = c(1, 1), shareInside = 1), 1:2)
    expect_true(all(is.na(calcDiagnostics(f)[, "Shares"])))
})

test_that("an entrant cannot contaminate pre-entry margins or become a CES observation", {
    f <- pilot_nested(c(.5, 1))
    e <- entrant("E", meanval = 2, cost = 1, priceStart = 2, nest = "C")
    joined <- simulate(f, counterfactual(entry = e))
    expect_equal(calcMargins(joined, TRUE)[1:3], calcMargins(f))
    expect_true(is.na(calcMargins(joined, TRUE)[4]))
    ces <- calibrate("ces", "bertrand", prices = c(2, 1), shares = c(.5, .5),
                     margins = c(.34, NA), ownerPre = 1:2, normIndex = 1)
    expanded <- simulate(ces, counterfactual(entry = e))
    expect_equal(calcDiagnostics(expanded)[, "Shares"], c(0, 0, NA), tolerance = 1e-6)
    nested <- specify("ces_nests", "bertrand", rep(3, 3),
                      list(gamma = 2, meanval = rep(1, 3), shareInside = 1,
                           sigma = c(A = 3, B = 4)), LETTERS[1:3], nests = c("B", "B", "A"))
    expect_true(all(is.na(calcDiagnostics(nested)[, "Shares"])))
    joint <- simulate(nested, counterfactual(entry = entrant("E", meanval = 2, cost = 1,
                                                          priceStart = 2, nest = "A")))
    expect_true(suppressWarnings(validObject(joint)))
    expect_equal(calcMargins(joint, TRUE)[1:3], calcMargins(nested))
})

test_that("nested prices exclude entrants before entry and include them on both sides of a later merger", {
    prices <- c(2, 3, 4)
    fit <- pilot_nested(c(B = .5, A = 1), p = prices)
    for (nest in c("B", "C")) {
        entry <- counterfactual(entry = entrant("E", meanval = 2, cost = 1,
                                                priceStart = 2, nest = nest))
        path <- simulate(fit, add_step(entry, ownership = c(Prod2 = "A")))
        entered <- result_at(path, 1)
        merged <- final_result(path)

        expect_equal(unname(calcPrices(entered, TRUE)), c(prices, NA_real_))
        after_entry <- calcPrices(entered, FALSE)
        expect_true(is.finite(after_entry[["E"]]))
        expect_equal(calcPrices(merged, TRUE), after_entry, tolerance = 1e-6)
        expect_true(is.finite(calcPrices(merged, FALSE)[["E"]]))
    }
})

test_that("translation and synthetic designs cannot assign conflicting scales to the same nest", {
    f <- specify("logit", "bertrand", c(3, 3, 3, 3),
                 list(alpha = -1, meanval = rep(3, 4)), LETTERS[1:4], insideSize = 100)
    nests <- c("B", "B", "A", "A")
    target <- suppressWarnings(respecify(f, demand = "logit_nests", nests = nests,
                                         sigma = c(A = .8, B = .6)))
    expect_equal(target@model@slopes$sigma, c(B = .6, A = .8))
    expect_equal(as.numeric(calcShares(target)), as.numeric(calcShares(f)))
    expect_error(respecify(f, demand = "logit_nests", nests = nests,
                           sigma = c(A = .8, A = .6)), "each nest")
    expect_error(synthetic_market(demand = "logit_nests", supply = "bertrand",
        n_firms = 2, n_products = 2, shares = c(.2, .1, .15, .25, .3),
        costs = c(40, 50, 60, 70, 80), reference_margin = .2, seed = 7,
        nests = c(nests, "C"), parameters = list(sigma = c(B = .6, A = .8, A = .7, C = 1))),
        "named")
})

test_that("CES auction spending shares and quantity-based Logit diagnostics retain their units", {
    p <- c(2, 2.5, 3)
    s <- c(.4, .35, .25)
    auction <- calibrate("ces", "auction2nd", prices = p, shares = s,
                         margins = 1 - sqrt(1 - s), ownerPre = LETTERS[1:3], insideSize = 100)
    # The auction fits margin moments, so unequal prices need not reproduce
    # the spending targets. Compute predicted expenditure independently.
    z <- auction@model@slopes
    spending <- unname(z$meanval * p^(1 - z$gamma))
    expect_equal(calcDiagnostics(auction)[, "Shares"],
                 100 * (1 - s / (spending / sum(spending))), tolerance = 1e-7)
    q <- c(.3, .25, .2)
    logit <- calibrate("logit", "bertrand", prices = p, shares = q,
                       margins = 1 / (2 * p * (1 - q)), ownerPre = LETTERS[1:3])
    expect_lt(max(abs(calcDiagnostics(logit)[, "Shares"])), 1e-5)
})

test_that("CES entry preserves the outside choice and exited products have zero share", {
    p <- c(2, 3, 3)
    common <- list(gamma = 2, meanval = c(1, .9, .8), shareInside = 1)
    flat <- specify("ces", "bertrand", p, common, LETTERS[1:3])
    nested <- specify("ces_nests", "bertrand", p, c(common, list(sigma = c(B = 4, A = 3))),
                      LETTERS[1:3], nests = c("B", "B", "A"))
    entry <- counterfactual(entry = entrant("new", 2, 1, 2, nest = "A"))
    joined <- simulate(nested, entry)
    expect_equal(calcShares(joined, TRUE, revenue = TRUE),
                 c(calcShares(nested, revenue = TRUE), 0))
    # Explicit outside normalization is separate from the numeraire budget
    # share. The outside nest has mass p0^(1 - gamma), here equal to one.
    open <- specify("ces_nests", "bertrand", p,
                    list(gamma = 2, meanval = c(1, .9, .8), shareInside = .6,
                         normIndex = NA_integer_, sigma = c(B = 4, A = 3)),
                    LETTERS[1:3], nests = c("B", "B", "A"))
    w <- c(1, .9, .8) * p ^ c(-3, -3, -2)
    mass <- c(sum(w[1:2])^(1/3), w[3]^(1/2))
    spent <- c(w[1:2] / sum(w[1:2]) * mass[1], mass[2]) / (1 + sum(mass))
    expect_equal(calcShares(open, revenue = TRUE), spent)
    expect_equal(calcShares(simulate(open, entry), TRUE, revenue = TRUE), c(spent, 0))
    for (fit in list(flat, nested)) {
        exited <- simulate(fit, counterfactual(exit = 3L))
        expect_equal(calcShares(exited, FALSE)[3], 0)
        expect_equal(sum(calcShares(exited, FALSE)), 1)
    }

    logit <- pilot_nested(c(B = .8, A = .7))
    joined <- simulate(logit, entry)
    expect_equal(unname(joined@parmsStart), c(-1, .8, .7))
})

test_that("separate nest scales recover substitution with a singleton between two free nests", {
    p <- c(2, 2.1, 2.4, 1.9, 2.25)
    nests <- c("b", "b", "a", "c", "c")
    for (family in c("ces", "logit", "alm")) {
        ces <- family == "ces"
        sigma <- if (ces) c(b = 3, a = 4, c = 5) else c(b = .5, a = 1, c = .7)
        # Generate margins independently from each product's own quantity derivative.
        shares <- function(price) {
            w <- if (ces) c(1.8, 1.2, .8, 1.6, 1.4) * price^(1 - sigma[nests]) else
                exp((c(3.2, 3.4, 2.5, 2.4, 2.9) - 1.5 * price) / sigma[nests])
            W <- tapply(w, nests, sum)
            scale <- sigma[names(W)]
            mass <- W^(if (ces) -1 / (1 - scale) else scale)
            as.numeric(w / W[nests] * mass[nests] / (1 + sum(mass)))
        }
        quantity <- function(price) if (ces) shares(price) / price else shares(price)
        s <- shares(p)
        margins <- -quantity(p) / (p * diag(numDeriv::jacobian(quantity, p)))
        constructor <- switch(family, ces = ces.nests, logit = logit.nests, alm = logit.nests.alm)
        set.seed(982)
        fit <- suppressWarnings(constructor(prices = p, shares = if (family == "alm") s/sum(s) else s,
            margins = margins, ownerPre = LETTERS[1:5], ownerPost = LETTERS[1:5],
            nests = nests, constraint = FALSE))
        expect_equal(fit@slopes$sigma[c("b","c")], sigma[c("b","c")], tolerance = 1e-3)
    }
})

test_that("entry cannot apply a calibrated singleton's placeholder elasticity to two products", {
    nests <- c("B", "B", "A")
    fit <- suppressWarnings(calibrate("ces_nests", "bertrand", c(2, 2.5, 3),
        shares = c(.3, .35, .15), margins = c(.4, .45, .6), ownerPre = LETTERS[1:3],
        nests = nests, parmsStart = c(2, 4)))
    expect_equal(unname(fit@model@slopes$sigma["A"]), 0)
    enter <- function(label, nest) entrant(label, 1, 1, 2, nest = nest)
    expect_error(simulate(fit, counterfactual(entry = enter("new", "A"))),
                 "nest 'A' requires a within-nest CES elasticity")
    # A single entrant in a new nest keeps the family's singleton convention.
    joined <- simulate(fit, counterfactual(entry = enter("one", "C")))
    expect_equal(unname(joined@slopes$sigma["C"]), 0)
    expect_true(all(is.finite(joined@pricePost)))
    expect_error(simulate(fit, counterfactual(entry = list(enter("one", "C"), enter("two", "C")))),
                 "nest 'C' requires a within-nest CES elasticity")
    # Replacing the incumbent in the same step also leaves a singleton.
    replaced <- simulate(fit, counterfactual(entry = enter("new", "A"), exit = 3L))
    expect_equal(calcShares(replaced, FALSE)[3], 0)
    expect_true(is.finite(tail(replaced@pricePost, 1)))
})
