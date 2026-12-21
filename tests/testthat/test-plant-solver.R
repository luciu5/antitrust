test_that("two followers respond jointly during calibration and simulation", {
    # MC = 2. With P = 14-Q each follower chooses (12-L)/3.
    # With P = 32/Q, L = Q*(Q/8-1), so leader profit peaks at Q = 12.
    for (linear in c(TRUE, FALSE)) {
        q <- if (linear) c(6, 2, 2) else c(6, 3, 3)
        p <- if (linear) 4 else 8/3
        fit <- calibrate(if (linear) "linear" else "loglin", "stackelberg",
            prices = p, quantities = matrix(q), margins = matrix(1 - 2/p, 3, 1),
            cost = rep("constant", 3), ownerPre = LETTERS[1:3],
            isLeaderPre = matrix(c(TRUE, FALSE, FALSE)))
        game <- simulate(fit, counterfactual(leader = matrix(FALSE, 3, 1)))
        expect_equal(as.numeric(game@slopes), -1, tolerance = 1e-5)
        expect_equal(as.numeric(game@quantityPre), q, tolerance = 1e-5)
        expect_equal(as.numeric(game@quantityPost),
            rep(if (linear) 3 else 32/9, 3), tolerance = 1e-5)
        expect_true(all(checkEquilibrium(game)$status == "pass"))
        if (linear) {
            # One follower produces one unit regardless of the leader's choice.
            fixed <- simulate(fit, counterfactual(capacity = c(Inf, 1, Inf)))
            expect_equal(as.numeric(fixed@quantityPost), c(5.5, 1, 2.75), tolerance = 1e-5)
            expect_true(all(checkEquilibrium(fixed)$status == "pass"))
            # A prohibitively costly follower cannot produce negative output.
            out <- suppressWarnings(simulate(fit, counterfactual(costs = c(0, 4, 0))))
            expect_equal(as.numeric(out@quantityPost), c(6, 0, 3), tolerance = 1e-5)
            expect_true(all(checkEquilibrium(out)$status == "pass"))
        }
    }
})

test_that("a binding Cournot capacity creates scarcity profit without raising physical costs", {
    fit <- calibrate("linear", "cournot", prices = 5, quantities = matrix(3, 3, 1),
        margins = matrix(.6, 3, 1), cost = rep("constant", 3), ownerPre = LETTERS[1:3])
    path <- simulate(fit, add_step(counterfactual(capacity = c(1, Inf, Inf)),
        costs = c(0, -.2, 0)))
    first <- result_at(path, 1)
    expect_equal(as.numeric(first@quantityPost), c(1, 11/3, 11/3), tolerance = 1e-6)
    expect_equal(as.numeric(calcMC(first, FALSE)), rep(2, 3), tolerance = 1e-6)
    expect_equal(as.numeric(calcMC(final_result(path), FALSE)), c(2, 1.6, 2), tolerance = 1e-6)
    expect_true(all(checkEquilibrium(path)$status == "pass"))
})

test_that("two product markets share a plant's capacity and shadow price", {
    # P1 = 10-Q1, P2 = 8-Q2. Costs are 2 per unit. Unconstrained
    # duopoly quantities are 8/3 and 2. Cutting plant 1's capacity to
    # 2 gives equal marginal profit of 2 in the two markets.
    q <- matrix(rep(c(8/3, 2), each = 2), 2)
    p <- c(14/3, 4)
    g <- suppressWarnings(cournot(p, q, margins = matrix(rep(1-2/p, each = 2), 2),
        cost = rep("constant", 2), ownerPre = 1:2, ownerPost = 1:2,
        capacitiesPost = c(2, Inf)))
    expect_equal(unname(g@quantityPost), matrix(c(4/3, 10/3, 2/3, 8/3), 2),
        tolerance = 1e-6)
    expect_true(all(checkEquilibrium(g)$status == "pass"))
})

test_that("Cournot ownership matrices count plants, not plant and market label lists", {
    # Four plants in one market, MC = 2. Merging two leaves three firms.
    # Linear P = 17 - Q gives P = 5.75. With constant elasticity 5/12,
    # the three-firm Lerner index is 4/5, giving P = 10.
    firms <- c(1, 1, 3, 4)
    ownership <- 1 * outer(firms, firms, "==")
    for (demand in c("linear", "loglin")) {
        fit <- calibrate(demand, "cournot", prices = 5, quantities = matrix(3, 4, 1),
            margins = matrix(.6, 4, 1), cost = rep("constant", 4), ownerPre = LETTERS[1:4])
        expect_error(simulate(fit, counterfactual(ownership = diag(2))), "4 x 4.*2 x 2")
        merged <- simulate(fit, counterfactual(ownership = ownership))
        expect_equal(as.numeric(merged@pricePost), if (demand == "linear") 5.75 else 10,
                     tolerance = 1e-5)
        expect_true(all(checkEquilibrium(merged)$status == "pass"))
    }
})
