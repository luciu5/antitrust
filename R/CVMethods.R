#' @title Compensating variation by demand and conduct model
#' @name CV-Methods
#' @docType methods
#' @aliases CV-methods CV CV,ANY-method CV,AIDS-method CV,CES-method CV,CESNests-method CV,Linear-method CV,LogLin-method CV,Logit-method CV,LogitBLP-method CV,LogitNests-method CV,Auction2ndLogit-method CV,Cournot-method
#'
#' @description Calculate the amount of money consumers would need to be
#'   as well off after the merger as they were before it. A positive value
#'   indicates consumer harm in the ordinary output-market models. The
#'   method's units depend on the demand model and on whether the analyst
#'   has supplied the size of the market.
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
#'   BLP integrates each draw's money-metric change over the available
#'   products. A fit with \code{s0 = 0} has no outside alternative.
#'   Positive CV represents a consumer loss in an ordinary output price
#'   game. The second-score Logit auction also
#'   accounts for changes in expected payments through supplier margins.
#'
#'   CES and nested CES require the outside expenditure share to be
#'   identified by the fit. For posted output prices, CV equals total
#'   baseline expenditure times the proportional change in the CES
#'   unit-expenditure index, including the outside good. With unknown
#'   expenditure the method returns the percentage change in that index.
#'   For input CES and second-score CES the inherited flat CES statistic
#'   retains its historical price-index convention. Conditional auction
#'   payments are insufficient to interpret that statistic as buyer CV.
#'   LA-AIDS requires the observed price levels.
#'   With missing inside expenditure it reports 100 times the log
#'   expenditure-index change. Linear demand requires a symmetric
#'   coefficient matrix. The \code{LogLin} method reports that CV is
#'   unavailable. Check the scale and availability before combining CV
#'   with any other monetary measure.
#' @seealso \code{\link{calcProducerSurplus}}, \code{\link{calcPriceDelta}},
#'   \code{\link{calcShares}}
#' @examples
#' fit <- calibrate("logit", "bertrand",
#'   prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
#'   margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
#'   insideSize = 100)
#' merged <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' # Compensation across the whole market, in the same currency as prices.
#' CV(merged)
#' @details This comparison requires a solved proposal. With a fitted
#'   market, first call \code{\link{simulate}} on the fit and the counterfactual.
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

# Quality changes a shared demand primitive. Keep pre-step demand consistent
# across quantities, the price equations and welfare, including after entry.
.state_meanval <- function(object, pre) {
  if (!pre) return(object@slopes$meanval)
  before <- attr(object, "antitrust_meanval_pre", exact = TRUE)
  if (is.null(before)) object@slopes$meanval else before
}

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

    result <- .5 * (pricePost - pricePre) * (quantityPre + quantityPost)
    logDemand <- demand == "log"
    if (any(logDemand)) {
      # Integrate inverse demand from post- to pre-merger output.
      q0 <- quantityPre[logDemand]
      q1 <- quantityPost[logDemand]
      power <- slopes[logDemand] + 1
      # At unit elasticity the primitive is logarithmic. Near it, avoid
      # subtracting two powers that both round to nearly one.
      area <- log(q0 / q1)
      near <- power != 0 & abs(power) < 0.5 & q0 > 0 & q1 > 0
      area[near] <- q1[near]^power[near] *
        expm1(power[near] * area[near]) / power[near]
      other <- power != 0 & !near
      area[other] <- (q0[other]^power[other] - q1[other]^power[other]) / power[other]
      result[logDemand] <- exp(intercepts[logDemand]) * area -
        pricePre[logDemand] * q0 + pricePost[logDemand] * q1
    }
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

    baseline <- .state_meanval(object, TRUE)
    VPre <- sum(exp(baseline + (object@pricePre - object@priceOutside) * alpha)[subsetPre]) + outVal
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

    inclusive <- function(prices, active, meanval) {
      utility <- sweep(outer(alphas, prices - object@priceOutside), 2, meanval, "+")
      if (!is.null(char_random)) utility <- utility + char_random
      utility[, !active | is.na(prices)] <- -Inf
      inside <- .blp_nested_log_inclusive(utility, sigmaNest)
      if (is.na(object@normIndex)) .blp_log1pexp(inside) else inside
    }

    VPre <- inclusive(object@pricePre, .cv_pre_subset(object, NULL), .state_meanval(object, TRUE))
    VPost <- inclusive(object@pricePost, object@subset, meanval)
    output <- ifelse(object@output, 1, -1)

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

    sharePost <- calcShares(object, pre = FALSE, revenue = TRUE)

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

    mass <- function(prices, meanval, active) {
      weight <- exp((meanval + prices * alpha) / sigma[nests])
      weight[!active] <- 0
      sum(tapply(weight, nests, sum, na.rm = TRUE)^sigma) + outVal
    }
    VPre <- mass(object@pricePre, .state_meanval(object, TRUE), .cv_pre_subset(object, NULL))
    VPost <- mass(object@pricePost, meanval, object@subset)

    result <- (if (object@output) 1 else -1) * log(VPost / VPre) / alpha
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
    meanvalPre <- .state_meanval(object, TRUE)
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

    meanvalPost <- object@slopes$meanval + alpha * (mcDelta - mcDeltaOut)


    pre_model <- object
    pre_model@slopes$meanval <- meanvalPre
    if (any(!subsetPre)) {
      pre_model@slopes$meanval[!subsetPre] <- -Inf
      pre_model@ownerPre[!subsetPre, ] <- 0
      pre_model@ownerPre[, !subsetPre] <- 0
      diag(pre_model@ownerPre)[!subsetPre] <- 1
    }
    marginPre <- calcMargins(pre_model, pre = TRUE, exAnte = TRUE)
    marginPost <- calcMargins(object, pre = FALSE, exAnte = TRUE)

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


# Convert a log unit-expenditure ratio to money at baseline utility.
.ces_cv_amount <- function(log_ratio, expenditure) {
  change <- unname(expm1(log_ratio))
  if (is.na(expenditure)) {
    warning("'insideSize' is NA. Calculating CV as a percentage of (aggregate) expenditure")
    return(100 * change)
  }
  expenditure * change
}

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "CES",
  definition = function(object, subsetPre = NULL) {
    if (is.null(object@slopes$alpha)) stop("CES CV requires an identified outside expenditure share")
    power <- 1 - object@slopes$gamma
    outside <- if (is.na(object@normIndex)) object@priceOutside^power else 0
    baseline <- .state_meanval(object, TRUE)
    mass <- function(price, active, weights) {
      outside + sum(weights[active] * price[active]^power, na.rm = TRUE)
    }
    pre <- mass(object@pricePre, .cv_pre_subset(object, subsetPre), baseline)
    post <- mass(object@pricePost, object@subset, object@slopes$meanval)
    log_ratio <- log(post / pre) / power

    # These models use input rates or conditional second-score payments.
    # Retain their historical index separately from Hicksian consumer CV.
    if (!object@output || methods::is(object, "Auction2ndCES")) {
      direction <- if (object@output) 1 else -1
      log_ratio <- direction * log_ratio / (1 + object@slopes$alpha)
    }
    .ces_cv_amount(log_ratio, object@mktSize)
  }
)

#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "CESNests",
  definition = function(object) {
    if (is.null(object@slopes$alpha)) stop("Nested CES CV requires an identified outside expenditure share")
    power <- 1 - object@slopes$gamma
    within_power <- 1 - object@slopes$sigma
    nests <- object@nests
    outside <- if (is.na(object@normIndex)) object@priceOutside^power else 0

    mass <- function(price, active, meanval) {
      active <- active & !is.na(price)
      weight <- meanval[active] * price[active]^within_power[nests[active]]
      group <- tapply(weight, nests[active], sum)
      present <- !is.na(group) & group > 0
      outside + sum(group[present]^(power / within_power[present]))
    }
    pre <- mass(object@pricePre, .cv_pre_subset(object, NULL), .state_meanval(object, TRUE))
    post <- mass(object@pricePost, object@subset, object@slopes$meanval)
    .ces_cv_amount(log(post / pre) / power, object@mktSize)
  }
)
