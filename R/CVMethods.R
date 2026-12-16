#' @title Methods For Calculating Compensating Variation (CV)
#' @name CV-Methods
#' @docType methods
#'
#' @aliases CV-methods
#' CV
#' CV,ANY-method
#' CV,AIDS-method
#' CV,CES-method
#' CV,CESNests-method
#' CV,Linear-method
#' CV,LogLin-method
#' CV,Logit-method
#' CV,LogitBLP-method
#' CV,LogitNests-method
#' CV,Auction2ndLogit-method
#' CV,VertBargBertLogit-method
#' CV,VertBarg2ndLogit-method
#' CV,Cournot-method
#'
#' @description Calculate the amount of money a consumer would need to
#' be paid to be just as well off as they were before the merger.
#'
#' @description
#' All the information needed to
#' compute CV is already available within the Logit, Nested Logit CES and Nested CES classes.
#' In CES and Nested CES, CV cannot be calculated if the outside share cannot be inferred.
#'
#' For AIDS, if the  \sQuote{insideSize}  slot to the \dQuote{AIDS} class equals NA, CV is calculated as a percentage of
#' total expenditure (revenues) on products included in the simulation. Otherwise CV is calculated in terms of dollars.
#' Pre-merger prices for all products in the market must be supplied in order for CV to be calculated.
#'
#' For Linear and LogLin, although no additional information is needed to calculate CV for
#' either the \dQuote{Linear} or \dQuote{LogLin} classes, The CV method will fail if
#' the appropriate restrictions on the demand parameters have not been imposed.
#'
#' @param object An instance of one of the classes listed above.
#' @param ... Additional arguments to pass to the method.
#' @param lim \dQuote{LogitBLP} class only. A length 2 numeric vector equal to the lower and upper quantiles of the price coefficient distribution over which to compute CV. Default c(0,1).
#'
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
    nonlinear <- demand != "linear"
    if (any(nonlinear)) {
      # Integrate inverse demand. At slope -1 the primitive is logarithmic.
      power <- slopes[nonlinear] + 1
      q0 <- quantityPre[nonlinear]
      q1 <- quantityPost[nonlinear]
      area <- ifelse(power == 0, log(q0 / q1),
                     (q0^power - q1^power) / power)
      positive <- power != 0 & q0 > 0 & q1 > 0
      area[positive] <- q1[positive]^power[positive] *
        expm1(power[positive] * log(q0[positive] / q1[positive])) / power[positive]
      result[nonlinear] <- exp(intercepts[nonlinear]) * area -
        pricePre[nonlinear] * q0 + pricePost[nonlinear] * q1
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
  definition = function(object) {
    alpha <- object@slopes$alpha
    meanval <- object@slopes$meanval
    subset <- object@subset
    mktSize <- object@mktSize

    # outVal <- ifelse(object@shareInside<1, 1, 0)
    outVal <- ifelse(is.na(object@normIndex), 1, 0)
    output <- ifelse(object@output, 1, -1)

    VPre <- sum(exp(meanval + (object@pricePre - object@priceOutside) * alpha)) + outVal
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

    # Quantile cutoffs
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

    expUtilPre <- exp(utilPre / sigmaNest)
    sumExpUtilPre <- rowSums(expUtilPre)
    insideIVPre <- sumExpUtilPre^sigmaNest
    VPre <- log(1 + insideIVPre)

    ## -------- Post-merger utility --------
    utilPost <- outer(alphas, (object@pricePost - object@priceOutside))
    utilPost[is.na(utilPost)] <- -Inf
    utilPost[, !object@subset] <- -Inf
    utilPost <- sweep(utilPost, 2, meanval, "+")

    if (!is.null(char_random)) {
      utilPost <- utilPost + char_random
    }

    expUtilPost <- exp(utilPost / sigmaNest)
    sumExpUtilPost <- rowSums(expUtilPost)
    insideIVPost <- sumExpUtilPost^sigmaNest
    VPost <- log(1 + insideIVPost)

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
  definition = function(object) {
    mktSize <- object@mktSize
    alpha <- object@slopes$alpha
    meanvalPre <- object@slopes$meanval
    idx <- object@normIndex
    subset <- object@subset
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    mcDelta <- object@mcDelta

    if (is.na(idx)) {
      outVal <- 1
      mcDeltaOut <- object@priceOutside
    } else {
      outVal <- 0
      mcDeltaOut <- object@mcDelta[idx]
    }

    meanvalPost <- meanvalPre + alpha * (object@mcDelta - mcDeltaOut)


    marginPre <- calcMargins(object, preMerger = TRUE, exAnte = TRUE)
    marginPost <- calcMargins(object, preMerger = FALSE, exAnte = TRUE)

    ## Add the elimination of first best option
    VPre <- sum(exp(meanvalPre), na.rm = TRUE) + outVal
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
  signature = "VertBargBertLogit",
  definition = function(object) {
    down <- object@down
    logitCV <- selectMethod("CV", class(down))

    return(logitCV(down))
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "VertBarg2ndLogit",
  definition = function(object) {
    down <- object@down
    mktSize <- down@mktSize

    alpha <- down@slopes$alpha
    meanvalPre <- down@slopes$meanval

    priceDelta <- calcPriceDelta(object, levels = TRUE)

    marginsPre <- calcMargins(object, preMerger = TRUE, level = TRUE)
    marginsPost <- calcMargins(object, preMerger = FALSE, level = TRUE)

    sharesPre <- calcShares(object, preMerger = TRUE, revenue = FALSE)
    sharesPost <- calcShares(object, preMerger = FALSE, revenue = FALSE)

    result <- sum(marginsPost$down * sharesPost, na.rm = TRUE) - sum(marginsPre$down * sharesPre, na.rm = TRUE)

    idx <- down@normIndex
    subset <- down@subset
    if (is.na(idx)) {
      outVal <- 1
      mcDeltaOut <- down@priceOutside
    } else {
      outVal <- 0
      mcDeltaOut <- down@mcDelta[idx]
    }


    meanvalPost <- meanvalPre + alpha * (priceDelta$up + down@mcDelta -
      mcDeltaOut)


    VPre <- sum(exp(meanvalPre), na.rm = TRUE) + outVal
    VPost <- sum(exp(meanvalPost[subset]), na.rm = TRUE) + outVal
    result <- result + log(VPost / VPre) / alpha

    if (!is.na(mktSize)) {
      result <- mktSize * result
    }
    return(result)
  }
)


#' @rdname CV-Methods
#' @export
setMethod(
  f = "CV",
  signature = "CES",
  definition = function(object) {
    alpha <- object@slopes$alpha
    mktSize <- object@mktSize

    if (is.null(alpha)) stop(" Sum of 'shares' must be less than 1  calculate Compensating Variation")

    gamma <- object@slopes$gamma
    meanval <- object@slopes$meanval
    output <- ifelse(object@output, 1, -1)


    outVal <- ifelse(is.na(object@normIndex), 1, 0)

    VPre <- sum(meanval * (object@pricePre / object@priceOutside)^(1 - gamma), na.rm = TRUE) + outVal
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
