#' @title Nash Bargaining Model with Logit Demand
#' @name BargainingLogit-Functions
#' @aliases bargaining.logit bargaining2nd.logit bargaining.logit.alm
#' @description Calibrate Logit demand and simulate a merger when buyers
#'   and sellers negotiate the prices of k differentiated products. The
#'   terms a seller can obtain depend in part on which alternatives the
#'   buyer would choose if their negotiation failed.
#' @param prices A length k vector of product prices.
#' @param shares A length k vector of product (quantity) shares. Values must be
#' between 0 and 1.
#' @param margins A length-k vector of proportional margins for
#'   \code{bargaining.logit()} and \code{bargaining.logit.alm()}.
#'   \code{bargaining2nd.logit()} takes conditional level margins.
#'   \code{NA} marks an unobserved margin where permitted.
# @param nests A length k factor of product nests.
# @param diversions A k x k matrix of diversion ratios with diagonal
# elements equal to -1. Default is missing, in which case diversion
# according to share is assumed.
#' @param normIndex Index of the inside product whose mean utility is set to zero
#'   in a closed market. By default the standard constructor uses product 1
#'   when shares sum to one, and \code{NA} for a market with an outside good.
#' @param ownerPre EITHER a vector of length k whose values
#' indicate which firm produced a product pre-merger OR
#' a k x k matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length k whose values
#' indicate which firm produced a product after the merger OR
#' a k x k matrix of post-merger ownership shares.
#' @param output a length 1 logical vector equal to TRUE if merger simulation performed
#' on output market, FALSE if simulation performed on input market. Default TRUE.
#' @param bargpowerPre Length-k vector of buyer bargaining powers in
#'   \eqn{[0,1]}, zero for full seller power and one for full buyer
#'   power. The default is 0.5 for each product. Ordinary
#'   \code{bargaining.logit()} fits a common value for missing powers
#'   when there are enough informative margin and share moments.
#'   Supply finite values for ALM and second-score routes, and keep
#'   powers below one wherever a finite buyer-to-seller power ratio is needed.
#' @param bargpowerPost Length-k vector of buyer powers for the
#'   counterfactual, defaulting to \code{bargpowerPre}. With ordinary
#'   \code{bargaining.logit()}, missing post powers can inherit the
#'   common power estimated from missing baseline powers.
#' @param insideSize An integer equal to total pre-merger units sold.
#' If shares sum to one, this also equals the size of the market.
#' @param mcDelta Length-k vector of cost changes, proportional
#'   for ordinary Logit bargaining and additive in price units for
#'   second-score Logit bargaining. Defaults to zero.
#' @param mcDeltaOutside A length 1 vector indicating the change in the marginal cost of the
#' outside good. Default is 0.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded. Default is a
#' length k vector of TRUE.
#' @param priceOutside Outside-good price, defaulting to zero.
#' @param priceStart A vector of length k whose elements give an
#' initial guess of equilibrium prices. default is \sQuote{prices}.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters passed
#' to the calibration routine optimizer (typically the \code{calcSlopes} method).
#' @param weights A length k vector of non-negative product weights used in
#' minimum-distance calibration. Default is \code{rep(1, length(shares))}.
#' @param solver A length-1 character vector specifying the solver algorithm used to calculate pre- and post-merger price equilibria. Options are \code{"nleqslv"} (default) or \code{"ag"} (Aggregative Games).
#' @param control.equ A list of  \code{\link[BB]{BBsolve}} control parameters passed
#' to the non-linear equation solver (typically the \code{calcPrices} method).
#' @param parmsStart A vector of length 2 of starting values for the non-linear equation solver.
#' @param mktElast Optional aggregate market elasticity used by the ALM
#'   calibration; the default \code{NA} keeps legacy calibration behavior.
#' @param labels A k-length vector of labels. Default is "Prod#", where
#' \sQuote{#} is a number between 1 and the length of \sQuote{prices}.
#'
#' @details Buyers and sellers negotiate prices for individual products.
#'   If negotiations fail, the buyer can turn to another product and the
#'   seller may still earn a margin on that sale. Thus the price a seller
#'   can negotiate depends on who owns the buyer's alternatives. A merger
#'   changes these disagreement payoffs even if the parties' bargaining
#'   powers stay the same.
#'
#'   \code{bargaining.logit} uses the Logit substitution probabilities
#'   to value the buyer's and seller's alternatives. The supplied buyer
#'   bargaining power determines how the gains from agreement are divided.
#'   \code{bargaining2nd.logit} applies the bargaining split to the gains
#'   over the next-best auction alternative. The ALM variant uses additional
#'   information to infer the outside share from shares among inside goods.
#' @return \code{bargaining.logit} returns an instance of \code{\linkS4class{BargainingLogit}},
#' a child class of \code{\linkS4class{Logit}}.
#' \code{bargaining2nd.logit} returns an instance of \code{\linkS4class{Bargaining2ndLogit}},
#' a child class of \code{\linkS4class{Auction2ndLogit}}.
#' @seealso \code{\link{procurement}}, \code{\link{logit}} for simulating mergers under a Nash-Bertrand pricing game with Logit demand, and \code{\link{auction2nd.logit}}
#' for simulating mergers under a 2nd score auction with Logit demand.
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @references Miller, Nathan (2014). \dQuote{Modeling the effects of mergers in procurement}
#' \emph{International Journal of Industrial Organization} , \bold{37}, pp. 201-208.
#'
#' @examples
#' # Rounded proportional margins for the market before bargaining changes.
#' p <- c(2, 2.2, 2.5)
#' s <- c(.35, .25, .20)
#' result <- bargaining.logit(p, s, c(.184, .149, .125),
#'   ownerPre = c("A", "B", "C"), ownerPost = c("A", "A", "C"),
#'   bargpowerPre = rep(.35, 3), bargpowerPost = c(.5, .5, .35),
#'   insideSize = 100)
#' calcMargins(result, preMerger = FALSE, level = FALSE)
#' calcPriceDelta(result)
#'
#' @rdname BargainingLogit-Functions
#' @export
bargaining.logit <- function(prices, shares, margins,
                             ownerPre, ownerPost,
                             bargpowerPre = rep(0.5, length(prices)),
                             bargpowerPost = bargpowerPre,
                             output = TRUE,
                             weights = rep(1, length(shares)),
                             normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                             mcDelta = rep(0, length(prices)),
                             subset = rep(TRUE, length(prices)),
                             priceStart = prices,
                             insideSize = NA_real_,
                             priceOutside = 0,
                             control.slopes,
                             control.equ,
                             labels = paste("Prod", 1:length(prices), sep = ""),
                             solver = c("nleqslv", "ag")) {
  solver <- match.arg(solver)

  ## Create BargainingLogit  container to store relevant data
  result <- new("BargainingLogit",
    prices = prices, shares = shares,
    margins = margins,
    normIndex = normIndex,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    bargpowerPre = bargpowerPre,
    bargpowerPost = bargpowerPost,
    output = output,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, sum(shares)),
    priceStart = priceStart,
    labels = labels,
    cls = "BargainingLogit"
  )

  if (!missing(control.slopes)) {
    result@control.slopes <- control.slopes
  }

  if (!missing(control.equ)) {
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)


  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)

  ## Calculate marginal cost
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)


  ## Solve Non-Linear System for Price Changes
  if (solver == "ag") {
    result@pricePre  <- calcPricesAG(result, preMerger = TRUE)
    result@pricePost <- calcPricesAG(result, preMerger = FALSE)
  } else {
    result@pricePre  <- calcPrices(result, preMerger = TRUE)
    result@pricePost <- calcPrices(result, preMerger = FALSE)
  }

  return(result)
}


#' @rdname BargainingLogit-Functions
#' @export
bargaining2nd.logit <- function(prices, shares, margins,
                                ownerPre, ownerPost,
                                bargpowerPre = rep(0.5, length(prices)),
                                bargpowerPost = bargpowerPre,
                                output = TRUE,
                                weights = rep(1, length(shares)),
                                normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                                mcDelta = rep(0, length(prices)),
                                subset = rep(TRUE, length(prices)),
                                insideSize = NA_real_,
                                mcDeltaOutside = 0,
                                control.slopes,
                                labels = paste("Prod", 1:length(prices), sep = "")) {
  if (missing(prices)) {
    prices <- rep(NA_integer_, length(shares))
  }
  ## Create Auction2ndLogit  container to store relevant data
  result <- new("Bargaining2ndLogit",
    prices = prices, shares = shares,
    margins = margins,
    normIndex = normIndex,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    bargpowerPre = bargpowerPre,
    bargpowerPost = bargpowerPost,
    output = output,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = mcDeltaOutside,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, sum(shares)),
    priceStart = rep(0, length(shares)),
    labels = labels,
    cls = "Bargaining2ndLogit"
  )

  if (!missing(control.slopes)) {
    result@control.slopes <- control.slopes
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)


  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)

  ## Calculate marginal cost
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)

  ## Solve Non-Linear System for Price Changes
  result@pricePre <- calcPrices(result, preMerger = TRUE)
  result@pricePost <- calcPrices(result, preMerger = FALSE)

  return(result)
}


#' @rdname BargainingLogit-Functions
#' @export
bargaining.logit.alm <- function(prices, shares, margins,
                                 ownerPre, ownerPost,
                                 bargpowerPre = rep(0.5, length(prices)),
                                 bargpowerPost = bargpowerPre,
                                 output = TRUE,
                                 weights = rep(1, length(shares)),
                                 mcDelta = rep(0, length(prices)),
                                 subset = rep(TRUE, length(prices)),
                                 priceStart = prices,
                                 insideSize = NA_real_,
                                 priceOutside = 0,
                                 parmsStart = c(NA_real_, NA_real_),
                                 control.slopes,
                                 control.equ,
                                 labels = paste("Prod", 1:length(prices), sep = ""),
                                 mktElast = NA_real_) {
  ## Create BargainingLogitALM  container to store relevant data
  result <- new("BargainingLogitALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    bargpowerPre = bargpowerPre,
    bargpowerPost = bargpowerPost,
    output = output,
    insideSize = insideSize,
    mktElast = mktElast,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    shareInside = 1, # ALM calibrates this
    priceStart = priceStart,
    parmsStart = parmsStart,
    labels = labels,
    cls = "BargainingLogitALM"
  )

  ## Set ballpark alpha starting value
  if (is.na(parmsStart[1])) {
    if (output) {
      result@parmsStart[1] <- -1 / (weighted.mean(prices, shares * weights))
    } else {
      result@parmsStart[1] <- 1 / (weighted.mean(prices, shares * weights))
    }
  }

  ## Set ballpark outside share starting value
  if (is.na(parmsStart[2])) {
    result@parmsStart[2] <- 0.1
  }

  if (!missing(control.slopes)) {
    result@control.slopes <- control.slopes
  }

  if (!missing(control.equ)) {
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)


  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)

  ## Calculate marginal cost
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)


  ## Solve Non-Linear System for Price Changes
  result@pricePre <- calcPrices(result, preMerger = TRUE)
  result@pricePost <- calcPrices(result, preMerger = FALSE)

  return(result)
}
