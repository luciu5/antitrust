test_that("nested BLP inversion recovers shares and utilities", {
    delta <- c(.5,.2,-.1)
    model <- suppressMessages(antitrust::sim(prices=c(1.5,1.8,2.1), shares=c(.30,.25,.15),
        supply="bertrand", demand="BLP", ownerPre=1:3, ownerPost=c(1,1,3),
        insideSize=100, demand.param=list(alpha=-1.5, sigma=.2, meanval=delta,
        sigmaNest=.5, integration="gauss-hermite", nNodes=5L)))
    target <- as.vector(calcShares(model))
    model@shares <- target
    model@shareInside <- sum(target)
    model@slopes$meanval <- NULL
    fit <- antitrust:::calcMeanval(model)
    expect_equal(as.vector(calcShares(fit)), target, tolerance=1e-8)
    expect_equal(unname(fit@slopes$meanval), delta, tolerance=1e-7)
})

test_that("Capacity auction probabilities exhaust purchase mass and follow bidder identity", {
  args <- list(capacities = c(.65, .30, .05), margins = c(.228, .209, .197),
               prices = c(3.89, 3.79, 3.74), reserve = NA, shareInside = .67,
               ownerPre = c("A", "B", "C"), ownerPost = c("A", "A", "C"),
               mcDelta = c(.2, 0, 0))
  auction <- do.call(auction2nd.cap, args)
  permutation <- c(3, 1, 2)
  permuted <- do.call(auction2nd.cap, lapply(args, function(x) {
      if (length(x) == 3L) x[permutation] else x
  }))

  expected <- c(A = 1.08 / 1.13, B = NA_real_, C = .05 / 1.13)
  expect_equal(calcShares(auction,FALSE,exAnte=FALSE), expected)
  expect_equal(sum(calcShares(auction,FALSE), na.rm=TRUE), cdfG(auction,preMerger=FALSE))
  outcomes <- function(x) list(calcShares(x,FALSE), calcPrices(x,FALSE), calcMC(x,preMerger=FALSE),
                               calcProducerSurplus(x,FALSE), cdfG(x,mean(x@pricePre),FALSE))
  original <- outcomes(auction)
  reordered <- outcomes(permuted)
  for (i in seq_along(original)) {
      expect_equal(as.numeric(reordered[[i]][order(permutation)]),
                   as.numeric(original[[i]]))
  }
  conditional <- calcMC(auction, preMerger = FALSE, exAnte = FALSE)
  expect_equal(calcMC(auction, t = c(1.08, .05), preMerger = FALSE, exAnte = FALSE), conditional)
  expect_true(is.na(cdfG(auction, -100, FALSE)[2]))
  invisible(capture.output(market <- summary(auction, market = TRUE)))
  gain <- sum(calcProducerSurplus(auction, FALSE), na.rm = TRUE) - sum(calcProducerSurplus(auction, TRUE))
  expect_equal(market[["Producer Benefit ($)"]], gain)
  one <- auction
  one@ownerPost[] <- "A"
  expect_equal(calcShares(one,FALSE,exAnte=FALSE), c(A=1,B=NA_real_,C=NA_real_))
  expect_true(all(is.na(calcPrices(one,FALSE)[2:3])))
  zero <- auction
  zero@mcDelta[3] <- -1
  expect_equal(unname(calcShares(zero,FALSE,exAnte=FALSE)[3]), 0)
  expect_true(is.na(calcPrices(zero,FALSE,exAnte=FALSE)[3]))
})

test_that("Cournot reductions internalize each partner at baseline quantities", {
  q <- c(40, 30, 20, 10)
  shares <- q / sum(q)
  make_cournot <- function(post) {
      cournot(prices = 10, quantities = matrix(q), margins = matrix(shares),
              mktElast = -1, ownerPre = 1:4, ownerPost = post)
  }

  fit <- make_cournot(c(1, 1, 1, 4))
  s <- drop(calcShares(fit, TRUE))[1:3]
  elasticity <- abs(unname(elast(fit, market = TRUE)))
  required <- (sum(s) - s) / elasticity
  expect_equal(as.numeric(cmcr(fit,market=FALSE,rel="price")), 100 * unname(required))
  expect_equal(unname(cmcr(fit,rel="price")), 100 * weighted.mean(required, s))
  expect_equal(as.numeric(cmcr(make_cournot(1:4))), 0)
  expect_equal(unname(cmcr.cournot(c(.05,.65),1.9,party=TRUE,rel="price")),100*c(.65,.05)/1.9)
})

test_that("Cournot CMCR weights plant outputs and keeps equal-share owners distinct", {
  f <- new("Cournot")
  q <- cbind(X = c(2, 3, 5, 5), Y = c(0, 1, 2, 3))
  dimnames(q)[[1]] <- LETTERS[1:4]
  f@quantityPre <- q
  f@labels <- dimnames(q)
  f@productsPre <- q > 0
  f@pricePre <- c(7, 10)
  f@slopes <- c(-.2, -.1)
  f@demand <- rep("linear", 2)
  f@intercepts <- c(10, 10.6)
  f@capacitiesPre <- rep(Inf, 4)
  f@mcfunPre <- rep(list(function(q) 5), 4)
  old <- c(1,1,2,3)
  new <- c(1,1,1,3)
  f@ownerPre <- outer(old,old,"==") * 1
  f@ownerPost <- outer(new,new,"==") * 1
  required <- cbind(X=c(1,1,1), Y=c(NA,.2,.1))
  dimnames(required)[[1]] <- LETTERS[1:3]
  expect_equal(cmcr(f, market=FALSE, levels=TRUE), required)
  weights <- q[1:3,,drop=FALSE]
  dollars <- colSums(required * weights, na.rm=TRUE)
  expect_equal(cmcr(f,levels=TRUE), dollars / colSums(weights))
  expect_equal(cmcr(f,rel="cost"), 100*dollars / colSums(weights*calcMC(f)[1:3]))
})

test_that("pricing pressure is the profit gradient at unequal prices", {
    p <- c(2, 3, 4)
    fit <- logit(prices = p, shares = c(.35, .25, .20), margins = c(.4, NA, NA),
                 ownerPre = 1:3, ownerPost = c(1, 1, 3), insideSize = 100)
    profit_change <- function(price) {
        changed <- fit
        changed@pricePre <- price
        q <- calcShares(changed, revenue = FALSE)
        sum(((price - fit@mcPost) * q)[1:2]) - ((price - fit@mcPre) * q)[1]
    }
    expect_equal(unname(upp(fit)[1]), numDeriv::grad(profit_change, p)[1],
                 tolerance = 1e-6)
})

test_that("unit-elastic Cournot welfare has the logarithmic limit", {
    model <- new("Cournot")
    model@demand <- "log"
    model@intercepts <- log(10)
    model@quantityPre <- matrix(5)
    model@quantityPost <- matrix(4)
    model@pricePre <- 2
    model@pricePost <- 2.5
    model@labels <- list("plant", "good")
    for (slope in c(-1, -1 + 1e-12)) {
        model@slopes <- slope
        expect_equal(unname(CV(model)), 10 * log(5 / 4), tolerance = 1e-9)
    }
})
