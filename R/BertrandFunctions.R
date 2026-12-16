#' @title Bertrand Calibration and Merger Simulation With Logit, CES and AIDS Demand
#' @name Bertrand-Functions
#' @aliases Bertrand bertrand.alm
#'
#' @description Simulate a merger among price-setting firms using observed
#' prices and quantities to construct the shares required by Logit, CES or
#' AIDS demand. Here k is the number of products.
#' @param demand A character vector indicating which demand system to use.
#' Currently allows logit (default), ces, or aids.
#' @param prices A required length-k vector of product prices.
#' @param quantities A length k vector of product quantities.
#' @param margins A length k vector of product margins. All margins must
#' be between 0 and 1, or NA.
#' @param diversions A k x k matrix of diversion ratios with diagonal
#' elements equal to -1. Default is missing, in which case diversion
#' according to revenue share is assumed.
#' @param ownerPre EITHER a vector of length k whose values
#' indicate which firm produced a product before the merger OR a
#' k x k matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length k whose values
#' indicate which firm produced a product after the merger OR
#' a k x k matrix of post-merger ownership shares.
#' @param mktElast A negative number equal to the industry pre-merger
#' price elasticity. Default is NA.
#' @param insideSize Size of all units included in the market. For logit,
#' this defaults to total quantity, while for aids and ces
#' this defaults to total revenues.
#' @param mcDelta A vector of length k where each element equals the
#' proportional change in a product's marginal costs due to
#' the merger. Default is 0, which assumes that the merger does not
#' affect any products' marginal cost.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded. Default is a
#' length k vector of TRUE.
#' @param parmStart \code{aids} only. A vector of length 2 whose elements give an
#' initial guess for "known" element of the diagonal of the demand matrix and the market elasticity.
#' @param priceOutside The price of the outside good.
#' Defaults to zero for Logit and one for CES.
#' @param priceStart A vector of length k whose elements give an
#' initial guess of the proportional change in price caused by the
#' merger.  For aids, the default is to draw k random elements from
#' a [0,1] uniform distribution. For ces and logit, the default is prices.
#' @param isMax If TRUE, checks to see whether computed price equilibrium
#' locally maximizes firm profits and returns a warning if not. Default is FALSE.
#' @param output a length 1 logical vector equal to TRUE if merger simulation performed on output market, FALSE if it is an input market. Default TRUE.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters passed
#' to the calibration routine optimizer (typically the \code{calcSlopes} method).
#' @param control.equ A list of  \code{\link[BB]{BBsolve}} control parameters passed
#' to the non-linear equation solver (typically the \code{calcPrices} method).
#' @param labels A k-length vector of labels.
#' @param ... Additional options to feed to the \code{\link[BB]{BBsolve}}
#' optimizer used to solve for equilibrium prices.
#'
#' @details For Logit, this function divides each quantity by total inside
#' quantity. For CES and AIDS it uses each product's share of inside
#' revenue. These shares describe the distribution of purchases among the
#' observed products. By themselves they cannot tell how much business the
#' market loses when all inside prices rise.
#'
#' With Logit or CES, the ALM calibration uses the observed margins and,
#' when supplied, the industry elasticity to fit demand with an unknown
#' outside share. Separating the outside share from the price response
#' requires independent information about both. Two margins that imply the
#' same restriction need not suffice. See \code{\link{logit.alm}} and
#' \code{\link{ces.alm}} for the restrictions specific to each family.
#' The \code{\link{aids}} route instead fits changes in budget shares
#' using diversion information and pricing conditions.
#' @return \code{bertrand.alm} returns an instance of class \code{\linkS4class{LogitALM}},
#' \code{\linkS4class{CESALM}}, or \code{\linkS4class{AIDS}},
#' depending upon the value of the \code{demand} argument.
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @seealso \code{\link{logit.alm}}, \code{\link{ces.alm}},
#'   \code{\link{aids}}, \code{\link{calibrate}}
#' @include Auction2ndLogitFunctions.R
NULL

#' @rdname Bertrand-Functions
#' @export
bertrand.alm <- function(
  demand = c("logit", "ces", "aids"),
  prices, quantities, margins,
  ownerPre, ownerPost,
  mktElast = NA_real_,
  insideSize = ifelse(demand == "logit", sum(quantities, na.rm = TRUE), sum(prices * quantities, na.rm = TRUE)),
  diversions,
  mcDelta = rep(0, length(prices)),
  subset = rep(TRUE, length(prices)),
  priceOutside = ifelse(demand == "logit", 0, 1),
  priceStart = prices,
  isMax = FALSE,
  output = TRUE,
  parmStart,
  control.slopes,
  control.equ,
  labels = paste("Prod", 1:length(prices), sep = ""),
  ...
) {
  demand <- match.arg(demand)


  shares_revenue <- shares_quantity <- quantities / sum(quantities)


  if (all(!is.na(prices))) shares_revenue <- prices * shares_quantity / sum(prices * shares_quantity)

  if (demand == "aids") {
    if (missing(prices)) {
      prices <- rep(NA_real_, length(shares_revenue))
    }

    if (missing(parmStart)) parmStart <- rep(NA_real_, 2)

    if (missing(priceStart)) priceStart <- runif(length(shares_revenue))

    if (missing(diversions)) {
      diversions <- tcrossprod(1 / (1 - shares_revenue), shares_revenue)
      diag(diversions) <- -1
    }
  } else if (demand %in% c("logit", "ces")) {
    if (missing(parmStart)) {
      parmStart <- rep(.1, 2)
      nm <- which(!is.na(margins))[1]
      if (demand == "logit") {
        parmStart[1] <- ifelse(output, -1, 1) / (margins[nm] * prices[nm] * (1 - shares_quantity[nm])) # ballpark alpha for starting values
      } else {
        parmStart[1] <- 1 / (margins[nm] * (1 - shares_revenue[nm])) - shares_revenue[nm] / (1 - shares_revenue[nm])
      } # ballpark gamma for starting values
    }
    if (missing(priceStart)) priceStart <- prices
  }


  result <- switch(demand,
    aids = new("AIDS",
      shares = shares_revenue, mcDelta = mcDelta, subset = subset,
      margins = margins, prices = prices, quantities = shares_revenue, mktElast = mktElast,
      insideSize = insideSize,
      ownerPre = ownerPre, ownerPost = ownerPost, parmStart = parmStart,
      diversion = diversions,
      priceStart = priceStart, labels = labels
    ),
    logit = new("LogitALM",
      prices = prices, shares = shares_quantity,
      margins = margins,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      mktElast = mktElast,
      mcDelta = mcDelta,
      subset = subset,
      priceOutside = priceOutside,
      priceStart = priceStart,
      shareInside = sum(shares_quantity),
      parmsStart = parmStart,
      insideSize = insideSize,
      output = output,
      labels = labels
    ),
    ces = new("CESALM",
      prices = prices, shares = shares_revenue,
      margins = margins,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      mktElast = mktElast,
      mcDelta = mcDelta,
      subset = subset,
      priceOutside = priceOutside,
      priceStart = priceStart,
      shareInside = sum(shares_revenue),
      parmsStart = parmStart,
      insideSize = insideSize,
      labels = labels
    ),
    linear = new("Linear",
      prices = prices, quantities = shares_quantity, margins = margins,
      shares = shares_quantity, mcDelta = mcDelta, subset = subset,
      ownerPre = ownerPre, diversion = diversions, symmetry = TRUE,
      ownerPost = ownerPost, priceStart = priceStart, labels = labels
    )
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

  ## Solve Non-Linear System for Price Changes (AIDS only)
  if (demand == "aids") {
    result@priceDelta <- calcPriceDelta(result, isMax = isMax, subset = subset, ...)
  }


  ## Calculate marginal cost
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)


  ## Solve Non-Linear System for Price Changes
  result@pricePre <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
  result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, subset = subset, ...)

  return(result)
}

# Flat Logit and CES use retention in their observed margin equations.
.fit_flat_bertrand <- function(result, solver, isMax, ..., revenueRetentionPre = NULL) {
  if (!is.null(revenueRetentionPre)) result <- setRetention(result, revenueRetentionPre)
  .fit_bertrand_prices(result, isMax, ..., .solver = solver)
}

# Shared by the unconstrained Bertrand Logit and CES constructors, including
# their nested and ALM variants. Only calibrate() requests a baseline fit.
.fit_bertrand_prices <- function(result, isMax, ..., .solver = "nleqslv",
                                 .baseline_only = FALSE) {
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)
  result <- calcSlopes(result)
  result@mcPre <- calcMC(result, TRUE)

  # A legacy caller can supply arbitrary arguments through ... . Never reuse
  # a baseline for a change in ownership, costs or the active product set.
  baseline <- isTRUE(.baseline_only) &&
    identical(result@ownerPre, result@ownerPost) &&
    all(result@mcDelta == 0) && all(result@subset)
  result@mcPost <- if (baseline) result@mcPre else calcMC(result, FALSE)

  solve_prices <- function(object, pre) {
    if (.solver == "ag") {
      calcPricesAG(object, preMerger = pre, isMax = isMax)
    } else {
      calcPrices(object, preMerger = pre, isMax = isMax, ...)
    }
  }
  result@pricePre <- solve_prices(result, TRUE)
  result@pricePost <- if (baseline) result@pricePre else solve_prices(result, FALSE)
  result
}
