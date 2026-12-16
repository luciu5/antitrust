# A (permanent). Positive signs alone miss a factor of 100, reversed
# diversion direction, and the distinction between cost and price bases.
test_that("standalone Bertrand screens respect percentage units at unequal prices", {
    p <- c(2, 3)
    m <- c(.4, .3)
    diversion <- rbind(c(-1, .6), c(.4, -1))
    owners <- c(1, 2)
    # Diverted units times the other product's dollar margin, per own price.
    pressure <- c(.6, .4) * rev(m * p) / p
    expect_equal(unname(upp.bertrand(p, m, diversion, owners)), 100 * pressure,
                 tolerance = 1e-10)
    # Each compensating savings amount also raises the margin on diverted
    # units. Solving the two scalar equations gives the geometric factor.
    savings <- (pressure + .6 * .4 * m) / (1 - .6 * .4)
    expect_equal(unname(cmcr.bertrand(p, m, diversion, owners, rel = "price")),
                 100 * savings, tolerance = 1e-10)
    expect_equal(unname(cmcr.bertrand(p, m, diversion, owners)),
                 100 * savings / (1 - m), tolerance = 1e-10)
})
