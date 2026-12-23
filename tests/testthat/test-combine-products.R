combination_fit <- function(nested = FALSE, owners = LETTERS[1:4], equal = FALSE) {
    p <- c(3, 3.5, 4, 4.5)
    mu <- if (equal) p else c(2, 4, 3, 4)
    parameters <- list(alpha = -1, meanval = mu)
    if (!nested) return(specify("logit", "bertrand", p, parameters, owners, insideSize = 90))
    parameters$sigma <- c(X = .7, Y = .7)
    specify("logit_nests", "bertrand", p, parameters, owners, insideSize = 90, nests = c("X", "Y", "X", "Y"))
}

test_that("combination solves the explicit replacement equilibrium for both Logit demands", {
    for (nested in c(FALSE, TRUE)) {
        f <- combination_fit(nested)
        ownership <- c(Prod2 = "A")
        label <- "Prod1 + Prod2"
        ordinary <- counterfactual(ownership = ownership)
        expect_identical(counterfactual(ownership = ownership, combine = FALSE), ordinary)
        entry <- entrant(label, meanval = 4, cost = min(f@model@mcPre[1:2]), nest = "Y")
        manual <- counterfactual(ownership = c(ownership, setNames("A", label)),
                                 entry = entry, exit = c("Prod1", "Prod2"))
        expected <- simulate(f, manual)
        computed <- simulate(f, counterfactual(ownership = ownership, combine = TRUE))
        expect_equal(computed@pricePost, expected@pricePost)
        expect_equal(calcShares(computed, FALSE), calcShares(expected, FALSE))
        expect_equal(computed@ownerPost, expected@ownerPost)
        expect_equal(computed@mcPost, expected@mcPost)
        expect_true(all(subset(checkEquilibrium(computed), check == "stationarity")$status == "pass"))
        path <- simulate(f, add_step(counterfactual(ownership = ownership, combine = TRUE),
                                     costs = c(Prod4 = -.05)))
        baseline <- compare(path, to = 1, outcomes = "quantity", market = FALSE)
        expect_equal(baseline$pre, c(unname(calcQuantities(f)), NA_real_))
        between <- compare(path, from = 1, to = 2, outcomes = "quantity", market = FALSE)
        expect_equal(between$pre[between$active_pre], unname(calcQuantities(computed, FALSE)[computed@subset]))
        expect_equal(compare(computed, market = FALSE, outcomes = "price")$pre,
                     c(f@model@pricePre, NA), ignore_attr = TRUE)
        reversed <- simulate(f, counterfactual(ownership = ownership,
            combine = list(products = c("Prod2", "Prod1"))))
        expect_equal(reversed@pricePost, computed@pricePost)
    }
})

test_that("staged integration preserves a portfolio and uses current demand and cost", {
    f <- combination_fit(TRUE, owners = c("A", "B", "A", "D"))
    merger <- counterfactual(ownership = c(Prod2 = "A"),
                             quality = c(Prod2 = 1), costs = c(Prod2 = -.6))
    idx <- 1:2
    first <- simulate(f, merger)
    mu <- max(first@slopes$meanval[idx])
    mc <- min(first@mcPost[idx])
    nest <- as.character(first@nests[idx[which.max(calcShares(first, FALSE, revenue = FALSE)[idx])]])
    sources <- c("Prod1", "Prod2")
    opts <- list(products = sources, label = "Combined")
    replacement <- entrant("Combined", mu, mc, nest = nest)
    explicit <- add_step(merger, entry = replacement, exit = sources, ownership = c(Combined = "A"))
    actual <- simulate(f, add_step(merger, combine = opts))
    expected <- simulate(f, explicit)
    a <- final_result(actual)
    expect_equal(a@pricePost, final_result(expected)@pricePost)
    expect_equal(a@ownerPost[3, 5], 1)
    expect_equal(unname(a@mcPost[5]), unname(mc))
    expect_equal(unname(a@slopes$meanval[5]), unname(mu))
    expect_equal(as.character(a@nests[5]), nest)
    next_step <- counterfactual(costs = c(Combined = -.1))
    expect_equal(final_result(simulate(actual, next_step))@pricePost,
                 final_result(simulate(expected, next_step))@pricePost)
})

test_that("cross-nest ties require a nest and direct overrides determine the entrant", {
    f <- combination_fit(TRUE, equal = TRUE)
    own <- c(Prod2 = "A")
    expect_error(simulate(f, counterfactual(ownership = own, combine = TRUE)), "tie")
    opts <- list(nest = "X", cost = 1, meanval = 2, label = "New")
    x <- simulate(f, counterfactual(ownership = own, combine = opts))
    y <- simulate(f, counterfactual(entry = entrant("New", 2, 1, nest = "X"),
                                    exit = 1:2, ownership = c(own, New = "A")))
    expect_equal(x@pricePost, y@pricePost)
    expect_error(simulate(f, counterfactual(combine = list(products = c("Prod1", "Prod2")))),
                 "share an owner")
    expect_error(simulate(f, counterfactual(ownership = own,
        combine = list(products = c("Prod1", "absent")))), "two distinct active")
    expect_error(counterfactual(combine = list(mc = 1)), "named list")
})

test_that("implicit multiproduct integration collapses both portfolios and warns only on inference", {
    for (nested in c(FALSE, TRUE)) {
        f <- combination_fit(nested, owners = c("A", "B", "A", "B"))
        own <- c(Prod2 = "A")
        sources <- paste0("Prod", 1:4)
        expect_silent(simulate(f, counterfactual(ownership = own)))
        expect_warning(x <- simulate(f, counterfactual(ownership = own,
            combine = list(label = "New"))), "full portfolios: Prod1, Prod2, Prod3, Prod4")
        replacement <- entrant("New", max(f@model@slopes$meanval), min(f@model@mcPre), nest = "Y")
        y <- simulate(f, counterfactual(ownership = c(Prod2 = "A", Prod4 = "A", New = "A"),
                                        exit = sources, entry = replacement))
        expect_equal(x@pricePost, y@pricePost)
        expect_equal(x@subset, c(rep(FALSE, 4), TRUE))
        expect_equal(x@ownerPost, y@ownerPost)
        expect_silent(confirmed <- simulate(f, counterfactual(ownership = own,
            combine = list(products = sources, label = "New"))))
        expect_equal(confirmed@pricePost, x@pricePost)
        ids <- c("A", "A", "A", "B")
        expect_warning(matrix_result <- simulate(f, counterfactual(
            ownership = 1 * outer(ids, ids, "=="), combine = list(label = "New"))),
            "full portfolios")
        expect_equal(matrix_result@pricePost, x@pricePost)
        expect_silent(z <- simulate(f, counterfactual(ownership = own,
            combine = list(products = c("Prod2", "Prod1"), label = "New"))))
        expect_equal(z@subset, c(FALSE, FALSE, TRUE, TRUE, TRUE))
        expect_equal(z@ownerPost[5, 3:4], c(1, 0), ignore_attr = TRUE)
    }
})
