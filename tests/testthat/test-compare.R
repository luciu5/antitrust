test_that("final levels never subtract different models or lose a path stage", {
    fit <- specify("logit", "bertrand", prices = c(2, 2.2), ownerPre = c("A", "B"),
                   parameters = list(alpha = -1, meanval = c(2.3, 2.4)))
    merger <- counterfactual(ownership = c(Prod2 = "A"), label = "Merger")
    path <- simulate(fit, add_step(merger, costs = c(Prod2 = -.10), label = "Saving"))
    a <- result_at(path, 1)
    b <- final_result(path)
    x <- compare(a = a, b = path, outcomes = "price")
    expect_equal(x$step, 1:2)
    expect_true(all(is.na(x$delta)))
    expect_equal(x$post, c(weighted.mean(a@pricePost, calcQuantities(a, FALSE)),
                           weighted.mean(b@pricePost, calcQuantities(b, FALSE))))
    expect_equal(compare(path, outcomes = "price")$reference_step, c(0L, 0L))
    y <- compare(path, from = "Merger", to = "Saving", market = FALSE, outcomes = "price")
    expect_equal(y$delta, unname(b@pricePost - a@pricePost))
    expect_equal(compare(a, outcomes = "consumer_welfare")$delta, -CV(a))
    expect_equal(compare(a, outcomes = "profit")$post, sum(calcProducerSurplus(a, FALSE)))
    expect_error(compare(a, a), "named")
    expect_error(compare(a, market = NA), "market")
})

test_that("A: entrant starting values do not become observed prices", {
    fit <- specify("logit", "bertrand", prices = c(2, 2.2), ownerPre = c("A", "B"),
                   parameters = list(alpha = -1, meanval = c(2.3, 2.4)))
    entry <- simulate(fit, counterfactual(entry = entrant("e", 1, .8, 2)))
    before <- serialize(entry, NULL)
    testthat::local_mocked_bindings(calcPrices = function(...) stop("unexpected solve"),
                                    .package = "antitrust")
    x <- compare(entry, outcomes = "price", market = FALSE)
    expect_true(is.na(x$pre[x$entity_id == "e"]))
    expect_true(is.na(compare(entry, outcomes = "price")$pct))
    expect_true(is.finite(compare(entry, outcomes = "price", reference = "final")$post))
    expect_identical(serialize(entry, NULL), before)
})
