test_that("plant KKT checks distinguish Cournot from joint follower responses", {
    # P = 14 - Q, MC = 2. Cournot gives (3,3,3). With one leader the
    # two followers jointly offset 2/3 of a change in leader output.
    g <- methods::new("Stackelberg")
    g@labels <- list(LETTERS[1:3], "good")
    g@demand <- "linear"
    g@intercepts <- 14
    g@slopes <- -1
    g@ownerPre <- g@ownerPost <- diag(3)
    g@productsPre <- g@productsPost <- matrix(TRUE, 3, 1)
    g@capacitiesPre <- g@capacitiesPost <- rep(Inf, 3)
    g@mcDelta <- numeric(3)
    g@mcfunPre <- g@mcfunPost <- rep(list(function(q) 2), 3)
    g@dmcfunPre <- g@dmcfunPost <- rep(list(function(q) 0), 3)
    g@isLeaderPre <- matrix(FALSE, 3, 1)
    g@isLeaderPost <- matrix(c(TRUE, FALSE, FALSE), 3, 1)
    g@quantityPre <- matrix(3, 3, 1)
    g@quantityPost <- matrix(c(6, 2, 2))
    g@pricePre <- 5
    g@pricePost <- 4
    d <- checkEquilibrium(g)
    expect_equal(sum(d$check == "quantity_kkt" & d$status == "pass"), 6)
    expect_true(all(d$status == "pass"))
    g@isLeaderPost[] <- FALSE
    d <- checkEquilibrium(g)
    expect_equal(d$product[d$status == "fail"], "A/good")
    g@quantityPost <- matrix(c(1.5, 1.5, 3))
    g@ownerPost[1:2, 1:2] <- 1
    g@pricePost <- 8
    # Joint ownership implies firm output 4, not 3.
    expect_true(any(checkEquilibrium(g)$status == "fail"))
    g@quantityPost <- matrix(c(2, 2, 4))
    g@pricePost <- 6
    expect_true(all(checkEquilibrium(g)$status == "pass"))
    g@pricePost <- 5
    expect_equal(subset(checkEquilibrium(g), status == "fail")$check, "inverse_demand")
})
