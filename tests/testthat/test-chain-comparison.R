test_that("linear comparisons use solved levels and mask the exit choke price", {
    p <- c(2, 2.2, 2.4, 2.1)
    q <- c(2, 1.8, 1.6, 1.4)
    b <- matrix(.12, 4, 4)
    diag(b) <- -2
    fit <- suppressWarnings(specify("linear", "bertrand", prices = p,
        ownerPre = LETTERS[1:4], quantities = q,
        parameters = list(slopes = b, intercepts = as.vector(q - b %*% p))))
    path <- simulate(fit, add_step(counterfactual(ownership = c(Prod2 = "A")),
        costs = c(Prod1 = -.05), exit = "Prod4"))
    tab <- compare(path, reference = "previous", market = FALSE)
    second <- subset(tab, step == 2 & outcome == "price")
    expect_equal(second$pre, as.numeric(calcPrices(result_at(path, 1), FALSE)))
    expect_true(is.na(second$post[second$entity_id == "Prod4"]))
    expect_equal(second$post[1:3], as.numeric(calcPrices(path)[1:3, 3]))
    first <- result_at(path, 1)
    market <- compare(path, reference = "previous")
    # Linear demand integrates exactly by the trapezoid rule.
    expected <- -sum((first@pricePost - first@pricePre) *
        (calcQuantities(first, TRUE) + calcQuantities(first, FALSE)) / 2)
    expect_equal(market$delta[market$step == 1 & market$outcome == "consumer_welfare"], expected)
})

test_that("ownership matrices cannot silently omit new products", {
    fit <- specify("logit", "bertrand", prices = c(2, 2.2, 2.5),
        ownerPre = LETTERS[1:3], parameters = list(alpha = -1, meanval = c(1, .8, .7)))
    entry <- counterfactual(entry = entrant("D", meanval = 1, cost = 1))
    expect_error(simulate(fit, add_step(entry, ownership = diag(3))),
        "4 x 4.*entrants.*3 x 3")
    expect_error(simulate(fit, counterfactual(ownership = matrix(1, 3, 2))),
        "3 x 3.*3 x 2")
})
