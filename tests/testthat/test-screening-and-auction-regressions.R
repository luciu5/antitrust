test_that("Bertrand UPP gives the direction of retained portfolio profit at unequal prices", {
  p <- c(2, 8, 6)
  s <- c(.35, .25, .20)
  alpha <- -1.2
  quality <- log(s / (1 - sum(s))) - alpha * p
  fit <- specify("logit", "bertrand", prices = p, ownerPre = 1:3,
                 parameters = list(alpha = alpha, meanval = quality),
                 insideSize = 80, baseline = "observed")
  profit <- function(step, products, costs) {
      price <- p
      price[1] <- price[1] + step
      weight <- exp(quality + alpha * price)
      share <- weight / (1 + sum(weight))
      sum((price - costs)[products] * share[products])
  }
  gradient <- function(products, costs) {
      h <- 1e-5
      (profit(h, products, costs) - profit(-h, products, costs)) / (2 * h)
  }

  converted <- specify("logit", "bertrand", prices = 100 * p, ownerPre = 1:3,
                       parameters = list(alpha = alpha / 100, meanval = quality),
                       insideSize = 80, baseline = "observed")
  for (saving in c(0, -.2)) {
      merger <- simulate(fit, ownerPost = c(1,1,3), mcDelta = c(saving,0,0))
      cents <- simulate(converted, ownerPost = c(1,1,3), mcDelta = c(saving,0,0))
      expect_equal(upp(cents), upp(merger), tolerance = 1e-8)
      expect_equal(unname(upp(merger)[1]), gradient(1:2, merger@mcPost) - gradient(1, merger@mcPre),
                   tolerance = 1e-8)
  }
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
  for (i in seq_along(outcomes(auction))) {
      expect_equal(as.numeric(outcomes(permuted)[[i]][order(permutation)]),
                   as.numeric(outcomes(auction)[[i]]))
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
  expect_warning(identity_fit <- make_cournot(1:4), "ownerPost.*ownerPre.*same")
  expect_equal(as.numeric(cmcr(identity_fit)), 0)
  expect_equal(unname(cmcr.cournot(c(.05,.65),1.9,party=TRUE,rel="price")),100*c(.65,.05)/1.9)
})

test_that("Observed heterogeneous retention identifies the known Logit price coefficient", {
  p <- c(10, 12, 11, 9)
  s <- c(.25, .20, .18, .17)
  owner <- c("A", "A", "B", "C")
  r <- c(.6, 1, .85, .9)
  alpha <- -.5
  J <- alpha * (diag(s) - tcrossprod(s))
  level <- solve(outer(owner, owner, "==") * sweep(t(J), 2, r, "*"), -r * s)
  f <- calibrate("logit", "bertrand", prices = p, shares = s, margins = level / p,
                 ownerPre = owner, insideSize = 1000, revenueRetentionPre = r)

  expect_equal(unname(f@model@slopes$alpha), alpha, tolerance = 1e-4)
  expect_equal(unname(calcMargins(f@model)), level / p, tolerance = 1e-4)
  expect_warning(
    direct <- logit(p,s,level/p,ownerPre=owner,ownerPost=owner,
                    revenueRetentionPre=setNames(r, paste0("Prod",1:4))[4:1]),
    "ownerPost.*ownerPre.*same"
  )
  expect_equal(direct@slopes$alpha, f@model@slopes$alpha)
  expect_equal(getRetention(direct), r)
  # With an inside numeraire, reported relative shares are normalized over
  # inside goods. A single margin still identifies the common price slope.
  inside <- s / sum(s)
  J <- alpha * (diag(inside) - tcrossprod(inside))
  level_inside <- solve(outer(owner, owner, "==") * sweep(t(J), 2, r, "*"), -r * inside)
  only_one <- c(level_inside[1] / p[1], rep(NA_real_, 3))
  closed <- logit(p, s, only_one, ownerPre = owner, ownerPost = c("A","A","A","C"),
                  normIndex = 2, revenueRetentionPre = r)
  expect_equal(unname(closed@slopes$alpha), alpha, tolerance = 1e-4)
  post <- c("A", "A", "A", "C")
  quality <- log(s / (1 - sum(s))) - alpha * p
  effective_cost <- p - level
  price_foc <- function(price) {
      w <- exp(quality + alpha * price)
      q <- w / (1 + sum(w))
      J <- alpha * (diag(q) - tcrossprod(q))
      r * q + drop((outer(post, post, "==") * t(J)) %*% (r * (price - effective_cost)))
  }
  benchmark <- nleqslv::nleqslv(p, price_foc, control = list(ftol = 1e-13))

  expect_lt(max(abs(benchmark$fvec)), 1e-9)
  expect_equal(unname(simulate(f, ownerPost=post)@pricePost), benchmark$x, tolerance=1e-4)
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

test_that("CES and AIDS pricing pressure uses physical quantity responses", {
  p <- c(2,2.2,2.5)
  for (family in c("ces","aids")) {
    args <- list(shares=c(.2,.3,.5), margins=c(.33,.36,.44), prices=p,
                 ownerPre=1:3, ownerPost=c(1,1,3))
    if (family == "ces") {
      # A single elasticity must rationalize all three Bertrand margins.
      args$shares <- c(.2,.3,.4)
      gamma <- 3.5
      args$margins <- 1 / (gamma - (gamma - 1) * args$shares)
    }
    f <- do.call(if (family == "ces") ces else aids,args)
    q <- function(x) {
      s <- f@shares
      if (family == "ces") {
        w <- s * (x/p)^(1-f@slopes$gamma)
        return(w/(1-sum(s)+sum(w))/x)
      }
      index <- exp(sum(s * log(x/p)))
      index^(1+f@mktElast) * drop(s+f@slopes %*% log(x/p))/x
    }
    scale <- q(p)[1] / calcShares(f, revenue=FALSE)[1]
    profit_change <- function(x) {
      sum(((x-f@mcPost)*q(x))[1:2]) - ((x-f@mcPre)*q(x))[1]
    }
    expect_equal(unname(upp(f)[1]), unname(numDeriv::grad(profit_change,p)[1]/scale),
                 tolerance=1e-6)
  }
})

test_that("signed input pressure at zero measures the change in buyer profit", {
  p <- c(.2,.1,.3)
  m <- specify("logit","bertrand",prices=p, parameters=list(alpha=.8,meanval=c(.2,.5,.3)),
               output=FALSE, ownerPre=1:3, insideSize=100, baseline="observed")
  f <- simulate(m,c(1,1,3),revenueRetentionPost=c(.8,.9,1))
  f@pricePre[1] <- 0
  profit_change <- function(price) {
    w <- exp(f@slopes$meanval + .8*(price-f@priceOutside))
    q <- w / (1+sum(w))
    sum((getRetention(f,FALSE)*(f@mcPost-price)*q)[1:2]) - ((f@mcPre-price)*q)[1]
  }
  expect_equal(unname(upp(f)[1]), numDeriv::grad(profit_change,f@pricePre)[1],
               tolerance=1e-6)
})
