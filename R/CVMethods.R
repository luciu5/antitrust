#' @title Compensating variation by demand and conduct model
#' @name CV-Methods
#' @docType methods
#' @aliases CV-methods CV CV,ANY-method CV,AIDS-method CV,CES-method CV,CESNests-method CV,Linear-method CV,LogLin-method CV,Logit-method CV,LogitBLP-method CV,LogitNests-method CV,Auction2ndLogit-method CV,Cournot-method
#'
#' @description Calculate the compensation a consumer would need after a
#'   simulated change to attain baseline well-being; positive values indicate
#'   harm in ordinary output markets.
#' @param object A simulated result with an applicable welfare method.
#' @param ... Method-specific arguments.
#' @param subsetPre Optional logical baseline product mask for flat Logit,
#'   CES and standard Logit second-score results. It defaults to the
#'   stored baseline mask after advancing a market, or to all products
#'   otherwise.
#' @param lim For \code{LogitBLP}, lower and upper weighted quantiles of the
#'   price-coefficient distribution used in welfare integration, default
#'   \code{c(0, 1)}. Included draw weights are renormalized.
#' @return Compensation in currency units when the model and baseline
#'   inside size permit it. Without scale, Logit methods report per-buyer
#'   amounts and the second-score Logit method reports per opportunity.
#'   CES and LA-AIDS can return expenditure percentages. General Cournot
#'   returns a vector by product market.
#'
#' @details Logit and nested Logit use changes in the inclusive value.
#'   BLP integrates money-metric welfare at the draw level. The current
#'   \code{LogitBLP} CV method includes an outside alternative in its
#'   log-sums even when the fitted model sets \code{s0 = 0}. For those
#'   fits the reported value is inconsistent with the fitted choice set.
#'   Use an independently calculated log-sum over the fitted alternatives
#'   for welfare in a no-outside-good BLP model.
#'   Positive CV represents a consumer loss in an ordinary output price
#'   game. The second-score Logit auction also
#'   accounts for changes in expected payments through supplier margins.
#'
#'   CES and nested CES require the outside expenditure share to be
#'   identified by the fit. Current flat and nested CES methods can
#'   return different expenditure scales. For a small single-price
#'   change at the baseline in an output market, the derivative of
#'   compensation with respect to price should equal baseline quantity.
#'   Verify this identity for the fitted CES model before reporting CV
#'   on a market currency scale or adding it to producer surplus.
#'   LA-AIDS requires the observed price levels.
#'   With missing inside expenditure it reports 100 times the log
#'   expenditure-index change. Linear demand requires a symmetric
#'   coefficient matrix. The \code{LogLin} method reports that CV is
#'   unavailable. Check the scale and availability before combining CV
#'   with any other monetary measure.
#' @seealso \code{\link{calcProducerSurplus}}, \code{\link{calcPriceDelta}},
#'   \code{\link{calcShares}}
#' @include CMCRMethods.R
#' @keywords methods
NULL

#' @rdname CV-Methods
#' @export
setGeneric(
  name = "CV",
  def = function(object, ...) {
    standardGeneric("CV")
  }
)

.cv_pre_subset <- function(object, subsetPre) {
  if (is.null(subsetPre)) {
    subsetPre <- attr(object, "antitrust_subset_pre", exact = TRUE)
    if (is.null(subsetPre)) return(rep(TRUE, length(object@shares)))
  }
  if (!is.logical(subsetPre) || length(subsetPre) != length(object@shares) ||
      anyNA(subsetPre) || !any(subsetPre)) {
    stop("'subsetPre' must retain at least one pre-market product")
  }
  subsetPre
}

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "Cournot",
  definition = function(object) {
    demand <- object@demand
    slopes <- object@slopes
    intercepts <- object@intercepts
    quantityPre <- colSums(object@quantityPre, na.rm = TRUE)
    quantityPost <- colSums(object@quantityPost, na.rm = TRUE)
    pricePre <- object@pricePre
    pricePost <- object@pricePost

    result <- ifelse(demand == "linear",
      .5 * (pricePost - pricePre) * (quantityPre - quantityPost),
      exp(intercepts) / (slopes + 1) * (quantityPre^(slopes + 1) - quantityPost^(slopes + 1)) - (quantityPre - quantityPost) * pricePre
    )

    result <- result + (pricePost - pricePre) * quantityPost
    names(result) <- object@labels[[2]]
    return(result)
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "Linear",
  definition = function(object) {
    slopes <- object@slopes

    if (!isTRUE(all.equal(slopes, t(slopes)))) {
      stop("price coefficient matrix must be symmetric in order to calculate compensating variation. Suggest setting 'symmetry=TRUE'")
    }

    intercept <- object@intercepts
    pricePre <- object@pricePre
    pricePost <- object@pricePost

    result <- sum(intercept * (pricePost - pricePre)) + .5 * as.vector(pricePost %*% slopes %*% pricePost - pricePre %*% slopes %*% pricePre)

    return(result)
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "Logit",
  definition = function(object, subsetPre = NULL) {
    subsetPre <- .cv_pre_subset(object, subsetPre)
    alpha <- object@slopes$alpha
    meanval <- object@slopes$meanval
    subset <- object@subset
    mktSize <- object@mktSize

    # outVal <- ifelse(object@shareInside<1, 1, 0)
    outVal <- ifelse(is.na(object@normIndex), 1, 0)
    output <- ifelse(object@output, 1, -1)

    VPre <- sum(exp(meanval + (object@pricePre - object@priceOutside) * alpha)[subsetPre]) + outVal
    uPost <- meanval + (object@pricePost - object@priceOutside) * alpha
    uPost[is.na(uPost)] <- -Inf
    VPost <- sum(exp(uPost)[subset]) + outVal

    result <- output * log(VPost / VPre) / alpha

    if (!is.na(mktSize)) {
      result <- result * mktSize
    }

    return(unname(result))
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "LogitBLP",
  definition = function(object, lim = c(0, 1)) {
    if (missing(lim)) lim <- c(0, 1)
    stopifnot(
      length(lim) == 2, is.numeric(lim), lim[1] >= 0, lim[2] <= 1, lim[1] < lim[2]
    )

    # Get parameters and data
    meanval <- object@slopes$meanval
    alphas <- object@slopes$alphas
    char_random <- object@slopes$char_random
    mktSize <- object@mktSize

    ## Integration points may be quadrature nodes rather than equally weighted
    ## draws. Use the fitted object's weights for trimming and aggregation.
    draw_weights <- .blp_draw_weights(object, length(alphas))
    qlo <- .blp_weighted_quantile(alphas, lim[1], draw_weights)
    qhi <- .blp_weighted_quantile(alphas, lim[2], draw_weights)

    keep <- alphas >= qlo & alphas <= qhi
    alphas <- alphas[keep]
    draw_weights <- draw_weights[keep]
    draw_weights <- draw_weights / sum(draw_weights)

    if (!is.null(char_random)) {
      char_random <- char_random[keep, , drop = FALSE]
    }

    nDraws <- length(alphas)

    if (nDraws == 0) {
      stop("No alpha draws remain after quantile trimming")
    }

    # Outside-good nesting parameter
    sigmaNest <- object@slopes$sigmaNest
    if (is.null(sigmaNest)) sigmaNest <- 1

    outVal <- ifelse(is.na(object@normIndex), 1, 0)
    output <- ifelse(object@output, 1, -1)

    ## -------- Pre-merger utility --------
    utilPre <- outer(alphas, (object@pricePre - object@priceOutside))
    utilPre[is.na(utilPre)] <- -Inf
    utilPre <- sweep(utilPre, 2, meanval, "+")

    if (!is.null(char_random)) {
      utilPre <- utilPre + char_random
    }

    VPre <- .blp_log1pexp(.blp_nested_log_inclusive(utilPre, sigmaNest))

    ## -------- Post-merger utility --------
    utilPost <- outer(alphas, (object@pricePost - object@priceOutside))
    utilPost[is.na(utilPost)] <- -Inf
    utilPost[, !object@subset] <- -Inf
    utilPost <- sweep(utilPost, 2, meanval, "+")

    if (!is.null(char_random)) {
      utilPost <- utilPost + char_random
    }

    VPost <- .blp_log1pexp(.blp_nested_log_inclusive(utilPost, sigmaNest))

    ## -------- Compensating Variation --------
    cvInd <- output * (VPost - VPre) / alphas

    result <- sum(draw_weights * cvInd)

    if (!is.na(mktSize)) {
      result <- result * mktSize
    }

    unname(result)
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "LogLin",
  definition = function(object) {
    stop("CV method not currently available for 'LogLin' Class")
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "AIDS",
  definition = function(object) {
    ## computes compensating variation using the closed-form solution found in LaFrance 2004, equation 10

    if (any(is.na(object@prices))) {
      stop("Compensating Variation cannot be calculated without supplying values to 'prices'")
    }


    slopes <- object@slopes
    intercepts <- object@intercepts
    pricePre <- log(object@pricePre)
    pricePost <- log(object@pricePost)
    insideSizePre <- object@insideSize

    sharePost <- calcShares(object, preMerger = FALSE, revenue = TRUE)

    # source: epstein and rubinfeld Assumption C (appendix)
    insideSizeDelta <- sum(sharePost * object@priceDelta) * (object@mktElast + 1)

    insideSizePost <- insideSizePre * (1 + insideSizeDelta)

    result <- sum(intercepts * (pricePost - pricePre)) + .5 * as.vector(t(pricePost) %*% slopes %*% pricePost - t(pricePre) %*% slopes %*% pricePre)


    if (is.na(insideSizePost)) {
      warning("Slot 'insideSize' is missing. Calculating CV as a percentage change in (aggregate) income")
      return(result * 100)
    } else {
      return(insideSizePost * (exp(result) - 1))
    }
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "LogitNests",
  definition = function(object) {
    nests <- object@nests
    alpha <- object@slopes$alpha
    sigma <- object@slopes$sigma
    meanval <- object@slopes$meanval
    mktSize <- object@mktSize

    outVal <- ifelse(is.na(object@normIndex), exp(alpha * object@priceOutside), 0)

    VPre <- sum(tapply(exp((meanval + object@pricePre * alpha) / sigma[nests]), nests, sum, na.rm = TRUE)^sigma) + outVal
    VPost <- sum(tapply(exp((meanval + object@pricePost * alpha) / sigma[nests]), nests, sum, na.rm = TRUE)^sigma) + outVal


    result <- log(VPost / VPre) / alpha
    if (!is.na(mktSize)) {
      result <- result * mktSize
    }
    names(result) <- NULL
    return(result)
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "Auction2ndLogit",
  definition = function(object, subsetPre = NULL) {
    subsetPre <- .cv_pre_subset(object, subsetPre)
    mktSize <- object@mktSize
    alpha <- object@slopes$alpha
    meanvalPre <- object@slopes$meanval
    idx <- object@normIndex
    subset <- object@subset
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    mcDelta <- .auction_effective_cost_delta(object)

    if (is.na(idx)) {
      outVal <- 1
      mcDeltaOut <- object@priceOutside
    } else {
      outVal <- 0
      mcDeltaOut <- mcDelta[idx]
    }

    meanvalPost <- meanvalPre + alpha * (mcDelta - mcDeltaOut)


    pre_model <- object
    if (any(!subsetPre)) {
      pre_model@slopes$meanval[!subsetPre] <- -Inf
      pre_model@ownerPre[!subsetPre, ] <- 0
      pre_model@ownerPre[, !subsetPre] <- 0
      diag(pre_model@ownerPre)[!subsetPre] <- 1
    }
    marginPre <- calcMargins(pre_model, preMerger = TRUE, exAnte = TRUE)
    marginPost <- calcMargins(object, preMerger = FALSE, exAnte = TRUE)

    ## Add the elimination of first best option
    VPre <- sum(exp(meanvalPre[subsetPre]), na.rm = TRUE) + outVal
    VPost <- sum(exp(meanvalPost[subset]), na.rm = TRUE) + outVal


    result <- outSign * log(VPost / VPre) / alpha
    result <- result + outSign * (sum(marginPost, na.rm = TRUE) - sum(marginPre, na.rm = TRUE))

    if (!is.na(mktSize)) {
      result <- mktSize * result
    }

    return(outSign * result)
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "CES",
  definition = function(object, subsetPre = NULL) {
    subsetPre <- .cv_pre_subset(object, subsetPre)
    alpha <- object@slopes$alpha
    mktSize <- object@mktSize

    if (is.null(alpha)) stop(" Sum of 'shares' must be less than 1  calculate Compensating Variation")

    gamma <- object@slopes$gamma
    meanval <- object@slopes$meanval
    output <- ifelse(object@output, 1, -1)


    outVal <- ifelse(is.na(object@normIndex), 1, 0)

    VPre <- sum((meanval * (object@pricePre / object@priceOutside)^(1 - gamma))[subsetPre], na.rm = TRUE) + outVal
    VPost <- sum(meanval * (object@pricePost / object@priceOutside)^(1 - gamma), na.rm = TRUE) + outVal

    result <- output * log(VPost / VPre) / ((1 + alpha) * (1 - gamma))

    result <- exp(result) - 1

    if (is.na(mktSize)) {
      warning("'insideSize' is NA. Calculating CV as a percentage of (aggregate) expenditure")
      return(result * 100)
    } else {
      return(mktSize * result)
    }
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "CESNests",
  definition = function(object) {
    alpha <- object@slopes$alpha
    mktSize <- object@mktSize


    if (is.null(alpha)) stop("'shareInside' must be between 0 and 1 to  calculate Compensating Variation")

    nests <- object@nests
    gamma <- object@slopes$gamma
    sigma <- object@slopes$sigma
    meanval <- object@slopes$meanval
    shareInside <- object@shareInside


    VPre <- sum(tapply(meanval * object@pricePre^(1 - sigma[nests]), nests, sum, na.rm = TRUE)^((1 - gamma) / (1 - sigma)))
    VPost <- sum(tapply(meanval * object@pricePost^(1 - sigma[nests]), nests, sum, na.rm = TRUE)^((1 - gamma) / (1 - sigma)))

    ## tempPre  <- log( sum( tapply(meanval * object@pricePre^(1-sigma[nests]),nests,sum) ^((1-gamma)/(1-sigma)) ) )
    ## tempPre  <- (gamma/(gamma-1)) * log( sum( tapply( meanval^((1-gamma)/(1-sigma[nests])) * object@pricePre^(-gamma),nests,sum)^((gamma-1)/gamma)) ) - tempPre

    ## tempPost  <- log( sum( tapply(meanval * object@pricePost^(1-sigma[nests]),nests,sum) ^((1-gamma)/(1-sigma)) ) )
    ## tempPost  <- (gamma/(gamma-1)) * log( sum( tapply( meanval^((1-gamma)/(1-sigma[nests])) * object@pricePost^(-gamma),nests,sum)^((gamma-1)/gamma)) ) - tempPost


    result <- log(VPost / VPre) / ((1 + alpha) * (1 - gamma))
    names(result) <- NULL

    if (is.na(mktSize)) {
      warning("'insideSize' is NA. Calculating CV as a percentage of (aggregate) expenditure")
      return(result * 100)
    } else {
      totExp <- mktSize * (1 + alpha)
      return(totExp * (exp(result) - 1))
    }
  }
)
