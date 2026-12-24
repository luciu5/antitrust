# With a portfolio the margin depends on the firm's total win probability.
auction_inputs <- function() {
  s <- c(.15, .20, .25, .20)
  owner <- c("A", "A", "B", "C")
  q <- ave(s, owner, FUN = sum)
  list(shares = s, margins = log1p(-q) / (-2.5 * q),
       ownerPre = owner, ownerPost = c("A", "A", "A", "C"))
}

test_that("omitting prices cannot erase the only informative conditional margin", {
  x <- auction_inputs()
  for (scale in c(1e-8, .01, 1, 100)) {
    args <- x
    args$margins <- c(NA, x$margins[2] * scale, NA, NA)
    z <- do.call(auction2nd.logit, args)
    expect_equal(z@slopes$alpha * scale, -2.5, tolerance = 1e-6)
    q <- ave(x$shares, x$ownerPost, FUN = sum)
    expected <- log1p(-q) / (-2.5 * q) - x$margins
    expect_equal(unname(calcPriceDelta(z)) / scale, expected, tolerance = 1e-6)
    expect_equal(unname(calcPriceDelta(z, levels = TRUE, exAnte = TRUE)) / scale,
                 expected * x$shares, tolerance = 1e-6)
    expect_error(calcPriceDelta(z, levels = FALSE), "baseline price")
  }
  expect_error(do.call(auction2nd.logit, c(x, list(weights = rep(0, 4)))), "weight")
  changed <- do.call(auction2nd.logit, c(x, list(mcDelta = c(-.1, 0, 0, 0))))
  expect_error(calcPriceDelta(changed, levels = TRUE, exAnte = TRUE), "baseline price")
})

test_that("expected transfers weight each period once when winning probabilities change", {
  z <- do.call(auction2nd.logit, c(auction_inputs(),
    list(prices = c(2, 2.1, 2.2, 2.5), mcDelta = c(-.1, -.05, 0, 0))))
  pre <- calcPrices(z, TRUE)
  post <- calcPrices(z, FALSE)
  a <- pre * calcShares(z, TRUE)
  b <- post * calcShares(z, FALSE)
  expect_equal(unname(calcPriceDelta(z)), unname(post / pre - 1))
  expect_equal(unname(calcPriceDelta(z, levels = TRUE, exAnte = TRUE)), unname(b - a))
  expect_equal(unname(calcPriceDelta(z, levels = FALSE, exAnte = TRUE)), unname(b / a - 1))
  expect_equal(calcPriceDelta(z, market = TRUE, levels = TRUE, exAnte = TRUE), sum(b - a))
})

test_that("a third party cannot dilute a merging party's mean price change", {
  z <- do.call(auction2nd.logit, c(auction_inputs(),
    list(prices = c(2, 2.1, 2.2, 2.5), mcDelta = c(-.1, 0, 0, 0))))
  for (index in c("paasche", "laspeyres")) {
    w <- calcShares(z, index == "laspeyres")[1:3]
    delta <- (calcPrices(z, FALSE) - calcPrices(z, TRUE))[1:3]
    expect_equal(calcPriceDelta(z, levels = TRUE, party = TRUE, index = index),
                 weighted.mean(delta, w))
  }
})

test_that("a small outside good cannot be rounded away before Logit inversion", {
  for (outside in c(.0015, .0005, 0)) {
    s <- c(.2, .3, .5 - outside)
    m <- 1 / (1 - s)
    p <- 2 * m + 3
    f <- calibrate("logit", "bertrand", prices = p, shares = s,
                   margins = m / p, ownerPre = letters[1:3])
    expect_equal(as.numeric(calcShares(f)), s, tolerance = 1e-6)
    expect_equal(as.numeric(f@model@slopes$alpha), -1, tolerance = 1e-5)
  }
})

test_that("exiting bids have zero expected spending but no conditional payment after exit", {
  z <- do.call(auction2nd.logit, c(auction_inputs(),
    list(prices = c(2, 2.1, 2.2, 2.5), subset = c(TRUE, TRUE, TRUE, FALSE))))
  before <- calcPrices(z, TRUE)
  after <- calcPrices(z, FALSE)
  q <- calcShares(z, FALSE)[1:3]
  expect_equal(calcPriceDelta(z, market = TRUE, levels = TRUE, exAnte = TRUE),
    sum(after[1:3] * q) - sum(before * calcShares(z, TRUE)))
  expect_equal(calcPriceDelta(z, market = TRUE, levels = TRUE, exAnte = FALSE),
    weighted.mean((after - before)[1:3], q))
  expect_true(is.na(calcPriceDelta(z, levels = TRUE)[4]))
})

test_that("CES expected payment changes use win shares, including their response to prices", {
  s <- c(.4, .35, .25)
  z <- auction2nd.ces(c(2, 2.5, 3), s, 1 - sqrt(1 - s),
                     ownerPre = LETTERS[1:3], ownerPost = c("A","A","C"))
  expected <- calcPrices(z, FALSE, exAnte = TRUE) - calcPrices(z, TRUE, exAnte = TRUE)
  expect_equal(unname(calcPriceDelta(z, levels = TRUE, exAnte = TRUE)), unname(expected))
})

test_that("price-free fitted auctions recover incremental cost effects after promotion", {
  x <- auction_inputs()
  f <- calibrate("logit","auction2nd", prices = rep(NA_real_, 4),
                 shares = x$shares, margins = x$margins, ownerPre = x$ownerPre)
  costs <- c(-.05, 0, 0, 0)
  z <- final_result(simulate(f, add_step(counterfactual(costs = costs),
                                          ownership = x$ownerPost)))
  a <- x$shares * exp(-2.5 * costs)
  q <- a / (1 - sum(x$shares) + sum(a))
  gain <- function(owner) {
    prob <- ave(q, owner, FUN = sum)
    log1p(-prob) / (-2.5 * prob)
  }
  expect_equal(as.numeric(calcShares(z, FALSE)), q)
  expect_equal(unname(calcPriceDelta(z)), gain(x$ownerPost) - gain(x$ownerPre))
})

test_that("an entrant's starting price cannot move a continuing-bidder index", {
  s <- c(.12,.18,.25,.25)
  f <- calibrate("logit","auction2nd", prices = rep(2,4), shares = s,
                 margins = log1p(-s)/(-2.5*s), ownerPre = 1:4)
  for (start in c(2, 5)) {
    z <- simulate(f, counterfactual(entry = entrant("E", 1, 1, start)))
    changes <- calcPrices(z,FALSE)[1:4] - calcPrices(f)[1:4]
    expect_equal(calcPriceDelta(z, market=TRUE, levels=TRUE),
                 weighted.mean(changes,calcShares(z,FALSE)[1:4]))
    expect_true(is.na(calcPriceDelta(z, levels=TRUE)[5]))
  }
})

test_that("unpriced auction margins identify outside demand or nest scales independently of starts", {
  s <- c(.1,.18,.25,.27)
  nest <- c("a","a","b","b")
  mass <- ave(s, nest, FUN = sum)
  # Withdrawing a sole bidder from its nest reduces inclusive demand.
  loss <- mass * (1 - (1 - s / mass)^.65)
  for (start in list(c(-1,.35), c(-3,.8))) {
    z <- auction2nd.logit.alm(shares = s / sum(s), margins = log1p(-s) / (-2.5*s),
      ownerPre = 1:4, ownerPost = c(1,1,3,4), parmsStart = start)
    expect_equal(unname(z@slopes$alpha), -2.5, tolerance = 1e-5)
    expect_equal(as.numeric(calcShares(z, TRUE)), s, tolerance = 1e-5)
    n <- auction2nd.logit.nests(shares = s, margins = log1p(-loss) / (-2.5*s),
      ownerPre = 1:4, ownerPost = c(1,1,3,4), nests = nest, parmsStart = start)
    expect_equal(unname(n@slopes$alpha), -2.5, tolerance = 1e-5)
    expect_equal(unname(n@slopes$sigma), rep(.65, 2), tolerance = 1e-5)
    expect_equal(as.numeric(calcShares(n, TRUE)), s, tolerance = 1e-5)
  }
  expect_error(auction2nd.logit.alm(shares = rep(.25,4), margins = rep(1,4),
    ownerPre = 1:4, ownerPost = c(1,1,3,4)), "identify")
})

test_that("a tiny win probability retains the limiting conditional markup", {
  s <- c(1e-18,.2,.3)
  z <- auction2nd.logit(shares=s, margins=log1p(-s)/(-2.5*s),
                       ownerPre=1:3, ownerPost=c(1,2,2))
  expect_equal(unname(calcMargins(z)[1]), 1/2.5)
})

test_that("entry cannot turn missing incumbent costs into a price observation", {
  s <- c(.12,.18,.25,.25)
  f <- calibrate("logit","auction2nd",prices=rep(NA_real_,4), shares=s,
                 margins=log1p(-s)/(-2.5*s),ownerPre=1:4)
  z <- simulate(f, counterfactual(entry=entrant("E",1,1,2)))
  entrant_mass <- exp(1) * (1 - sum(s))
  expect_equal(unname(calcShares(z,FALSE)), c(s,entrant_mass)/(1 + entrant_mass))
  expect_true(all(is.finite(calcPriceDelta(z)[1:4])))
  expect_true(is.na(calcPriceDelta(z)[5]))
})

test_that("priced input auctions recover positive markdowns and retain the surviving nest scale", {
  shares <- c(.1,.18,.25,.27)
  nest <- c("a","a","b","b")
  mass <- ave(shares, nest, FUN = sum)
  sigma <- c(.5,.5,.8,.8)
  loss <- mass * (1 - (1 - shares / mass)^sigma)
  margins <- -log1p(-loss) / (2.5 * shares)
  expect_warning(z <- auction2nd.logit.nests(prices = 2:5, shares = shares, margins = margins,
    nests = nest, ownerPre = 1:4, ownerPost = 1:4, output = FALSE,
    constraint = FALSE, parmsStart = c(2,.6,.6), subset = c(FALSE,FALSE,TRUE,TRUE)),
    "ownerPost.*ownerPre.*same")
  expect_equal(unname(z@slopes$alpha), 2.5, tolerance = 1e-5)
  expect_equal(unname(z@slopes$sigma), c(.5,.8), tolerance = 1e-5)
  expect_equal(calcMargins(z), margins, tolerance = 1e-5)
  # After nest a exits, only nest b competes with the outside option.
  q <- shares[3:4] / (1 - sum(shares[1:2]))
  loss <- sum(q) * (1 - (1 - q / sum(q))^.8)
  expect_equal(calcMargins(z, FALSE)[3:4], -log1p(-loss) / (2.5 * q), tolerance = 1e-5)
})

test_that("singleton auction nests reduce to flat Logit and priced moments cannot disappear", {
  x <- auction_inputs()
  x$margins[-2] <- NA_real_
  flat <- do.call(auction2nd.logit, x)
  for (common in c(TRUE, FALSE)) {
    expect_warning(z <- do.call(auction2nd.logit.nests,
      c(x, list(nests = 1:4, constraint = common))), "singleton|one product")
    expect_equal(z@slopes$alpha, flat@slopes$alpha)
    expect_equal(calcPriceDelta(z), calcPriceDelta(flat))
  }
  expect_error(auction2nd.logit.nests(prices = c(2, NA, 4, 5), shares = x$shares,
    margins = auction_inputs()$margins, nests = c(1,1,2,2), ownerPre = 1:4,
    ownerPost = x$ownerPost), "transaction prices")
})
