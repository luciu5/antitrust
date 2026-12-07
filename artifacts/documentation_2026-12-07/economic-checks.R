# Reproduce the economic comparisons in the December 2026 documentation audit.
# Run with the candidate installed first on .libPaths(). Values printed for
# implementation discrepancies are observations, not regression targets.
library(antitrust)
stopifnot(as.character(packageVersion("antitrust")) == "0.99.43.9000")

prices <- c(2, 2.2, 2.5)
shares <- c(.35, .25, .20)
owners <- c("A", "B", "C")
merger <- c("A", "A", "C")
retail <- logit(prices, shares, c(.40, .35, .30), ownerPre = owners,
                ownerPost = merger, insideSize = 100)
alpha <- retail@slopes$alpha
population <- 100 / sum(shares)
outside <- 1 - sum(shares)
quantity <- function(price) {
  weights <- shares * exp(alpha * (price - prices))
  population * weights / (outside + sum(weights))
}
divert <- function(jacobian) -sweep(t(jacobian), 1, diag(jacobian), "/")
check <- function(label, actual, expected, tolerance = 1e-7) {
  error <- max(abs(actual - expected))
  cat(label, format(error, digits = 5), "\n")
  stopifnot(is.finite(error), error < tolerance)
}

# Differentiate physical sales and dollar sales separately at unequal prices.
jacobian <- numDeriv::jacobian(quantity, prices)
revenue_jacobian <- numDeriv::jacobian(function(p) p * quantity(p), prices)
elasticity <- jacobian * outer(1 / quantity(prices), prices)
check("Logit elasticity error", elast(retail), elasticity)
check("Logit quantity diversion error", diversion(retail), divert(jacobian))
check("Logit price-weighted diversion error", diversion(retail, revenue = TRUE),
      divert(jacobian) * outer(1 / prices, prices))
print(c(quantity = divert(jacobian)[1, 2],
        price_weighted = diversion(retail, revenue = TRUE)[1, 2],
        revenue_derivative = divert(revenue_jacobian)[1, 2]))

# Evaluate each price derivative of profit at the old prices and the costs
# implied by the reported compensating reductions.
cost <- calcMC(retail)
cmcr_percent <- cmcr(retail, rel = "cost")
party <- names(cmcr_percent)
cost[party] <- cost[party] * (1 - cmcr_percent / 100)
joint <- outer(merger, merger, "==")
gradient <- quantity(prices) + colSums(jacobian * joint * (prices - cost))
print(cmcr_percent)
check("CMCR maximum absolute profit derivative", gradient, 0)
inclusive_value <- function(price) {
  log1p(sum(exp(log(shares / outside) + alpha * (price - prices))))
}
check("Market CV error", CV(retail), population / alpha *
        (inclusive_value(retail@pricePost) - inclusive_value(retail@pricePre)))

# AIDS holds its matrix of expenditure-share slopes fixed. The price
# perturbation is in levels so the own and cross derivatives use the same unit.
budget <- aids(c(.2, .3, .5), c(.33, .36, .44), prices = c(2.9, 3.4, 2.2),
               ownerPre = owners, ownerPost = merger, insideSize = 100,
               priceStart = c(.01, .02, .01))
budget_share <- function(p) drop(budget@shares + budget@slopes %*%
                                   log(p / budget@pricePre))
check("AIDS share diversion error", diversion(budget),
      divert(numDeriv::jacobian(budget_share, budget@pricePre)))
print(c(HMT_minus_share = max(abs(diversionHypoMon(budget) - diversion(budget))),
        HMT_minus_quantity = max(abs(diversionHypoMon(budget) -
                                       diversion(budget, revenue = FALSE)))))

# Construct single-product Logit margins from an outside share and slope.
p <- c(2, 2.5, 3)
inside_shares <- c(.5, .3, .2)
inside <- .75
slope <- -2
margin <- -1 / (slope * p * (1 - inside * inside_shares))
alm <- logit.alm(p, inside_shares, margin, ownerPre = owners, ownerPost = merger)
print(c(outside = 1 - alm@shareInside, alpha = alm@slopes$alpha))

# Recover baseline relative qualities from expenditure-share ratios, then
# differentiate demand from the nested CES expenditure system independently.
p <- c(2, 2.1, 2.3, 2.4, 1.7)
target <- c(.17, .14, .25, .11, .13)
group <- c(1, 1, 2, 2, 3)
gamma <- 2.3
sigma <- c(4.2, 4.2, 0)
group_total <- drop(rowsum(target, group))
quality <- target / group_total[group] *
  (group_total[group] / (1 - sum(target)))^((1 - sigma[group]) / (1 - gamma)) *
  p^(sigma[group] - 1)
expenditure <- function(price) {
  weight <- quality * price^(1 - sigma[group])
  nest <- drop(rowsum(weight, group))
  index <- nest^((1 - gamma) / (1 - sigma))
  weight / nest[group] * index[group] / (1 + sum(index))
}
elasticity <- numDeriv::jacobian(function(x) expenditure(x) / x, p) *
  outer(p / target, p)
nested <- ces.nests(p, target, -1 / diag(elasticity), nests = factor(group),
                    ownerPre = 1:5, ownerPost = c(1, 1, 3, 4, 5), insideSize = 100,
                    parmsStart = c(2, 4))
print(c(nested@slopes$gamma, nested@slopes$sigma))
check("Nested CES share error", calcShares(nested, revenue = TRUE), target)
cat("Nested CES elasticity error", max(abs(elast(nested) - elasticity)), "\n")

# Check the HMT at equality and verify a candidate without a merging party.
boundary <- max(calcPriceDeltaHypoMon(retail, 1:2))
print(c(boundary = boundary, at_boundary = HypoMonTest(retail, 1:2, ssnip = boundary),
        just_below = HypoMonTest(retail, 1:2, ssnip = boundary - 1e-8),
        nonparty_2010 = HypoMonTest(retail, 3, hmg = "2010")))

# Four plants serve one market with inverse demand P = 10 - Q/4 and
# marginal costs q_i/cap_i. Solve P + q_i P' = q_i/cap_i for observed data.
cap <- c(.5, .6, .7, .8)
system <- matrix(-.25, 4, 4)
diag(system) <- -.5 - 1 / cap
q <- drop(solve(system, rep(-10, 4)))
p <- 10 - .25 * sum(q)
margin <- 1 - q / cap / p
before <- diag(4)
after <- before
after[1, 2] <- after[2, 1] <- 1
plants <- cournot(p, matrix(q, ncol = 1), margins = matrix(margin, ncol = 1),
                  ownerPre = before, ownerPost = after)
print(c(nonparty_plants_2010 = HypoMonTest(plants, plantIndex = 3:4, prodIndex = 1,
                                           ssnip = .001, hmg = "2010")))
print(tryCatch(HypoMonTest(plants, plantIndex = 1:2, prodIndex = 2),
               error = conditionMessage))
post_shares <- as.vector(calcShares(plants, preMerger = FALSE))
print(c(reported_post_HHI = hhi(plants, FALSE),
        by_post_owner = HHI(post_shares, c("AB", "AB", "C", "D"))))

# Maximize the input buyers' total surplus allowing their offered rates
# to cross zero, holding product 3 at its observed rate.
p <- c(.2, .1, .3)
s <- c(.405, .315, .18)
input <- specify("logit", "bertrand", prices = p, ownerPre = owners,
                 parameters = list(alpha = .8, meanval = log(s / .1) - .8 * (p - 1)),
                 insideSize = 100, priceOutside = 1, output = FALSE, baseline = "observed")
input_merger <- simulate(input, merger)
surplus <- function(candidate) {
  price <- replace(p, 1:2, candidate)
  weight <- s * exp(.8 * (price - p))
  supply <- weight / (.1 + sum(weight))
  sum((input_merger@mcPre[1:2] - candidate) * supply[1:2])
}
signed <- optim(p[1:2], surplus, method = "BFGS", control = list(fnscale = -1))
stopifnot(signed$convergence == 0)
print(rbind(signed_maximum = signed$par, HMT = calcPricesHypoMon(input_merger, 1:2)))

# With sigma = 0 and no outside option, expected utility is the inside
# log-sum. Adding one to its exponential sum changes its welfare derivative.
no_outside <- specify("blp", "bertrand", prices = prices, ownerPre = 1:3,
                      s0 = 0, insideSize = 100,
                      parameters = list(alpha = -1.5, sigma = 0,
                                        meanval = c(.2, .1, -.1),
                                        draws = 0, drawWeights = 1))
blp <- simulate(no_outside, merger)
log_inside <- function(p) log(sum(exp(blp@slopes$meanval -
                                        1.5 * (p - blp@priceOutside))))
print(c(reported_BLP_CV = CV(blp), no_outside_logsum =
          100 * (log_inside(blp@pricePost) - log_inside(blp@pricePre)) / -1.5))

# A common 0.10 increase in a closed unit-demand market with 100 consumers
# needs exactly 10 in aggregate compensation, independent of substitution.
uniform <- no_outside@model
uniform@pricePost <- uniform@pricePre + .10
print(c(reported_uniform_CV = CV(uniform), exact_compensation = 100 * .10))

# Owners have unequal financial interests and retain separate control.
print(c(generalized_HHI = HHI(c(.5, .5), matrix(c(.01, .99, .9, .1), 2),
                              control = diag(2))))

# For a marginal price increase, compensating expenditure must change
# at the observed consumption of the product whose price moves (Shephard's
# lemma). Test at identical pre/post prices before perturbing one price.
p <- c(2, 2.2, 2.5)
w <- c(.35, .25, .20)
models <- list(flat = ces(p, w, 1 / (3 * (1 - w) + w), ownerPre = owners,
                          ownerPost = merger, insideSize = 100),
               nested = ces.nests(p, w, c(.40, .35, .30), ownerPre = owners,
                                  ownerPost = merger, nests = c(1, 1, 2),
                                  parmsStart = c(2, 4), insideSize = 100))
for (family in names(models)) {
  model <- models[[family]]
  model@pricePost <- model@pricePre
  base_cv <- CV(model)
  model@pricePost[1] <- model@pricePost[1] + 1e-6
  cat(family, "reported CV derivative", (CV(model) - base_cv) / 1e-6,
      "baseline quantity", calcQuantities(model)[1], "\n")
}
