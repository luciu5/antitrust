#' @title Differentiated second-score auctions with Logit or CES demand
#' @name Auction2ndLogit-Functions
#' @aliases auction2nd.logit auction2nd.logit.nests auction2nd.logit.alm auction2nd.ces auction2nd.ces.alm
#'
#' @description Calibrates consumer demand using (Nested) Logit and then
#' simulates the price effect of a merger between two firms
#' under the assumption that all firms in the market are playing a
#' differentiated products 2nd score auction game.
#' @description Let k denote the number of products produced by all firms playing the
#' auction game below.
#' @param prices A length k vector of product prices.
#' @param shares A length-k vector of quantity or win shares for Logit
#'   and expenditure shares for CES. ALM uses inside-only shares.
#' @param margins For the Logit constructors, length-k expected
#'   conditional margins in price units. In the CES constructors,
#'   supply proportional margins. Use \code{NA} for missing moments
#'   where supported. Observed-data BLP uses proportional margins
#'   through \code{\link{calibrate}}, a separate interface.
#' @param nests A length k factor of product nests.
#' @param diversions A k x k matrix of diversion ratios with diagonal
#' elements equal to -1. Default is missing, in which case diversion
#' according to share is assumed.
#' @param normIndex An integer equalling the index (position) of the
#' inside product whose mean value is normalized (zero for Logit,
#' one for CES). Default
#' is 1, unless \sQuote{shares} sum to less than 1, in which case the default is
#' NA and an outside good is assumed to exist.
#' @param ownerPre EITHER a vector of length k whose values
#' indicate which firm produced a product pre-merger OR
#' a k x k matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length k whose values
#' indicate which firm produced a product after the merger OR
#' a k x k matrix of post-merger ownership shares.
#' @param output a length 1 logical vector equal to TRUE if merger simulation performed
#' on output market, FALSE if simulation performed on input market. Default TRUE.
#' @param mktElast a negative value indicating market elasticity. Default is NA.
#' @param insideSize Baseline inside quantity for Logit or inside
#'   expenditure for CES. For Logit with an outside option, divide
#'   by the inside win share to find the total opportunity scale.
#' @param mcDelta Length-k vector of cost changes, with zero by
#'   default. Logit second-score uses additive cost levels;
#'   the CES constructors use proportional changes.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded.Default is a
#' length k vector of TRUE.
#' @param mcDeltaOutside A length 1 vector indicating the change in the marginal cost of the
#' outside good. Default is 0.
#' @param priceOutside A length 1 vector indicating the price of the outside good. Default is 1.
#' @param priceStart A vector of length k of starting values for the non-linear equation solver.
#' @param parmsStart For \code{auction2nd.logit.alm}, a length 2 vector of starting values used to solve for
#' price coefficient and the share of the outside good. The first element should
#' always be the price coefficient and the second should be
#' the outside good. For \code{auction2nd.logit.nests}, a length n+1 vector of starting values used to solve for
#' price coefficient and the nesting parameters. The first element should
#' always be the price coefficient and the remaining elements should be
#' the nesting parameters.
#' @param constraint if TRUE, then the nesting parameters for all
#' non-singleton nests are assumed equal. If FALSE, then each
#' non-singleton nest is permitted to have its own value. Default is
#' TRUE.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters passed
#' to the calibration routine optimizer (typically the \code{calcSlopes} method).
#' @param weights A length k vector of non-negative product weights used in
#' minimum-distance calibration. Default is \code{rep(1, length(shares))}.
#' @param labels A k-length vector of labels. Default is "Prod#", where
#' \sQuote{#} is a number between 1 and the length of \sQuote{prices}.
#'
#' @details The winning supplier offers its best-scoring product.
#'   The second score is based on the strongest competing supplier or
#'   outside option; combining portfolios can change that alternative.
#'   The methods report expected transaction outcomes. In
#'   \code{\link{calcPrices}}, \code{exAnte = FALSE} conditions on
#'   that product winning, while \code{exAnte = TRUE} weights by its
#'   win probability. Request the conditioning explicitly.
#'
#' Using product prices, quantity shares and all of the
#' product margins from at least one firm, \code{auction2nd.logit} is able to
#' recover the price coefficient and product mean valuations in a
#' Logit demand model. \code{auction2nd.logit} then uses these
#' calibrated parameters to simulate a merger between two firms, under the assumption that firms are participating in a 2nd score procurement auction.
#'
#'
#' \code{auction2nd.logit.nests} is identical to \code{auction2nd.logit} except that it assumes
#' that products can be grouped into nests. Additional margin information is needed to
#' identify th nesting parameters.
#'
#' \code{auction2nd.logit.alm} is identical to \code{auction2nd.logit} except that it assumes
#' that an outside product exists and uses additional margin
#' information to estimate the share of the outside good.
#'
#' @return \code{auction2nd.logit} returns an instance of \code{\linkS4class{Auction2ndLogit}},
#' a child class of \code{\linkS4class{Logit}}. \code{auction2nd.logit.nests} returns an instance of \code{\linkS4class{Auction2ndLogitNests}}.
#' \code{auction2nd.logit.alm} returns an instance of \code{\linkS4class{Auction2ndLogitALM}}.
#'
#' @seealso \code{\link{logit}}, \code{\link{ces}},
#'   \code{\link{auction2nd.cap}}, \code{\link{calcPrices}},
#'   \code{\link{calcMargins}}, \code{\link{calibrate}}, \code{\link{simulate}}
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @references Miller, Nathan (2014). \dQuote{Modeling the effects of mergers in procurement}
#' \emph{International Journal of Industrial Organization} , \bold{37}, pp. 201-208.
#'
#' @examples
#' # Baseline firms each sell one product with a win probability below one.
#' prices <- c(2, 2.2, 2.5)
#' shares <- c(.35, .25, .20)
#' # Conditional margin in price units for a known coefficient of -2.5.
#' margins <- log1p(-shares) / (-2.5 * shares)
#' result <- auction2nd.logit(prices, shares, margins,
#'   ownerPre = c("A", "B", "C"), ownerPost = c("A", "A", "C"))
#' calcPrices(result, preMerger = FALSE, exAnte = FALSE)
#' calcPrices(result, preMerger = FALSE, exAnte = TRUE)
#' @include Auction2ndCapFunctions.R
NULL

#' @rdname Auction2ndLogit-Functions
#' @export
auction2nd.logit <- function(prices, shares, margins,
                             ownerPre, ownerPost,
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
  result <- new("Auction2ndLogit",
    prices = prices, shares = shares,
    margins = margins,
    normIndex = normIndex,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    output = output,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = mcDeltaOutside,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, sum(shares)),
    priceStart = rep(0, length(shares)),
    labels = labels,
    cls = "Auction2ndLogit"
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


#' @rdname Auction2ndLogit-Functions
#' @export
auction2nd.logit.nests <- function(prices, shares, margins,
                                   nests, diversions,
                                   ownerPre, ownerPost,
                                   weights = rep(1, length(shares)),
                                   normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                                   mcDelta = rep(0, length(prices)),
                                   subset = rep(TRUE, length(prices)),
                                   insideSize = NA_real_,
                                   mcDeltaOutside = 0,
                                   parmsStart,
                                   constraint = TRUE,
                                   output = TRUE,
                                   control.slopes,
                                   labels = paste("Prod", 1:length(prices), sep = "")) {
  if (missing(prices)) {
    prices <- rep(NA_integer_, length(shares))
  }


  if (missing(diversions)) {
    diversions <- matrix(NA, nrow = length(shares), ncol = length(shares))
  }


  nests <- factor(nests, levels = unique(nests)) # factor nests, keeping levels in the order in which they appear
  nNestParm <- sum(tapply(nests, nests, length) > 1) # count the number of  non-singleton nests
  nMargins <- length(margins[!is.na(margins)])
  maxNests <- nMargins - 1


  if (nNestParm > maxNests) {
    stop("Additional margins must be supplied in order to calibrate nesting parameters")
  }

  if (missing(parmsStart)) {
    nNests <- nlevels(nests)
    parmsStart <- runif(nNests + 1) # nesting parameter values are assumed to be between 0 and 1
    parmsStart[1] <- -1 * parmsStart[1] # price coefficient is assumed to be negative

    if (constraint) {
      parmsStart <- parmsStart[1:2]
    }
  }


  if (constraint && length(parmsStart) != 2) {
    stop("when 'constraint' is TRUE, 'parmsStart' must be a vector of length 2")
  } else if (!constraint && nNestParm + 1 != length(parmsStart)) {
    stop("when 'constraint' is FALSE, 'parmsStart' must be a vector of length ", nNestParm + 1)
  }

  ## Create Auction2ndLogitNests  container to store relevant data
  result <- new("Auction2ndLogitNests",
    prices = prices, shares = shares,
    margins = margins,
    normIndex = normIndex,
    nests = nests,
    diversion = diversions,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = mcDeltaOutside,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, sum(shares)),
    priceStart = rep(0, length(shares)),
    parmsStart = parmsStart,
    constraint = constraint,
    output = output,
    labels = labels,
    cls = "Auction2ndLogit"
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


#' @rdname Auction2ndLogit-Functions
#' @export
auction2nd.logit.alm <- function(prices, shares, margins,
                                 ownerPre, ownerPost,
                                 mktElast = NA_real_,
                                 insideSize = NA_real_,
                                 weights = rep(1, length(shares)),
                                 mcDelta = rep(0, length(prices)),
                                 subset = rep(TRUE, length(prices)),
                                 mcDeltaOutside = 0,
                                 parmsStart,
                                 output = TRUE,
                                 control.slopes,
                                 labels = paste("Prod", 1:length(prices), sep = "")) {
  if (missing(parmsStart)) {
    parmsStart <- rep(.1, 2)
    nm <- which(!is.na(margins))[1]
    parmsStart[1] <- (ifelse(output, 1, -1)) / (margins[nm] * log(1 - shares[nm])) # ballpark alpha for starting values
  }


  if (missing(prices)) {
    prices <- rep(NA_integer_, length(shares))
  }


  ## Create Auction2ndLogitALM  container to store relevant data
  result <- new("Auction2ndLogitALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    mktElast = mktElast,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = mcDeltaOutside,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
    priceStart = rep(0, length(shares)),
    parmsStart = parmsStart,
    output = output,
    labels = labels,
    cls = "Auction2ndLogit"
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
