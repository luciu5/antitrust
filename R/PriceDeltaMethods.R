#' @title Methods For Calculating Price Delta
#' @name PriceDelta-Methods
#' @docType methods

#' @aliases calcPriceDelta calcPriceDelta,ANY-method calcPriceDelta,Antitrust-method calcPriceDelta,AIDS-method calcPriceDelta,Auction2ndLogit-method calcPriceDelta,Cournot-method
#'
#' @description For Antitrust, the method computes equilibrium price changes
#' due to a merger assuming that firms are playing a
#' Nash-Bertrand or Cournot game. This is a wrapper method for computing
#' the difference between pre- and post-merger equilbrium prices.
#' @description For AIDS, the method computes equilibrium price changes
#' due to a merger assuming that firms are playing a
#' Nash-Bertrand or Cournot game and LA-AIDS. This method calls a non-linear
#' equations solver to find a sequence of price changes that satisfy
#' the Bertrand FOCs.
#' @param object An instance of one of the classes listed above.
#' @param levels TRUE requests a price difference in the original units.
#'   FALSE (default) requests a proportion, so \code{0.05} means five
#'   percent. For a nonpositive baseline rate, prefer level changes.
#' @param market If TRUE, calculates (post-merger) share-weighted average of metric. Default is FALSE.
#' @param party If TRUE, calculates (post-merger) share-weighted average of metric for merging parties. Default is FALSE.
#' @param index If "paasche",calculates market-wide price changes using post-merger predicted shares. If  "laspeyres",
#' calculates price index using pre-merger shares. Default is "paasche".
#' @param isMax If TRUE, uses numerical derivatives to determine if
#' equilibrium price vector is a local maximum. Default is FALSE.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded. Default is a
#' length k vector of TRUE.
#' @param exAnte If \sQuote{exAnte} equals TRUE then the
#' \emph{ex ante} expected result for each firm is produced, while FALSE produces the
#' expected result conditional on each firm winning the auction. Default is FALSE, unless \sQuote{market} is TRUE.
#' @param ... Additional values that may be used to change the default values of the non-linear
#' equation solver.
#'
#' @return For ordinary product price methods, a vector of product
#'   changes or an aggregate index. Inactive or unmatched products can
#'   yield missing values. The ordinary proportional method returns
#'   missing product changes for nonpositive baseline prices.
#' @seealso \code{\link{calcPrices}}, \code{\link{calcPriceDeltaHypoMon}},
#'   \code{\link{summary-methods}}
#' @details This comparison requires a solved proposal. With a fitted
#'   market, first call \code{\link{simulate}} on the fit and the counterfactual.
#' @include ParamsMethods.R
#' @keywords methods
NULL

setGeneric(
  name = "calcPriceDelta",
  def = function(object, levels = FALSE, market = FALSE, party = FALSE, isMax = FALSE, index = c("paasche", "laspeyres"), ...) {
    standardGeneric("calcPriceDelta")
  }, signature = "object"
)

## Method to compute price changes
#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Antitrust",
  definition = function(object, levels = FALSE, market = FALSE, party = FALSE,
                        index = c("paasche", "laspeyres"), ...) {
    index <- match.arg(index)
    
    pricePre <- object@pricePre
    pricePost <- object@pricePost
    
    # Product-level changes
    if (levels) {
      priceDelta <- pricePost - pricePre
    } else {
      priceDelta <- rep(NA_real_, length(pricePre))
      valid <- !is.na(pricePre) & !is.na(pricePost) & pricePre > 0
      priceDelta[valid] <- pricePost[valid] / pricePre[valid] - 1
      
      if (any(!is.na(pricePre) & pricePre <= 0)) {
        warning("Non-positive pre-merger prices detected; returning NA for corresponding product-level percent changes")
      }
    }
    
    # Aggregate market/party index
    if (market || party) {
      sharesPre <- calcShares(object, preMerger = TRUE, revenue = FALSE, ...)
      sharesPre <- sharesPre / sum(sharesPre, na.rm = TRUE)
      
      sharesPost <- calcShares(object, preMerger = FALSE, revenue = FALSE, ...)
      sharesPost <- sharesPost / sum(sharesPost, na.rm = TRUE)
      
      if (party) {
        ownerPre <- ownerToMatrix(object, preMerger = TRUE)
        ownerPost <- ownerToMatrix(object, preMerger = FALSE)
        
        isParty <- rowSums(abs(ownerPost - ownerPre)) > 0
        sharesPre <- sharesPre[isParty]
        sharesPost <- sharesPost[isParty]
        pricePre <- pricePre[isParty]
        pricePost <- pricePost[isParty]
      }
      
      valid_idx <- !is.na(pricePre) & !is.na(pricePost)
      
      if (levels) {
        if (index == "paasche") {
          priceDelta <- sum(sharesPost[valid_idx] *
                              (pricePost[valid_idx] - pricePre[valid_idx]),
                            na.rm = TRUE)
        } else {
          priceDelta <- sum(sharesPre[valid_idx] *
                              (pricePost[valid_idx] - pricePre[valid_idx]),
                            na.rm = TRUE)
        }
      } else {
        if (index == "paasche") {
          num <- sum(sharesPost[valid_idx] * pricePost[valid_idx], na.rm = TRUE)
          den <- sum(sharesPost[valid_idx] * pricePre[valid_idx], na.rm = TRUE)
        } else {
          num <- sum(sharesPre[valid_idx] * pricePost[valid_idx], na.rm = TRUE)
          den <- sum(sharesPre[valid_idx] * pricePre[valid_idx], na.rm = TRUE)
        }
        
        if (!is.finite(den) || abs(den) < sqrt(.Machine$double.eps)) {
          warning("Aggregate pre-merger price index is zero or too close to zero; returning NA")
          priceDelta <- NA_real_
        } else {
          priceDelta <- num / den - 1
        }
      }
    }
    
    return(priceDelta)
  }
)

#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Cournot",
  definition = function(object, levels = FALSE, market = TRUE, ...) {
    callNextMethod()
  }
)


#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "AIDS",
  definition = function(object, levels = FALSE, market = FALSE, party = FALSE, isMax = FALSE, index = c("paasche", "laspeyres"), subset, ...) {
    index <- match.arg(index)


    priceDelta <- object@priceDelta


    if (market || party) {
      if (!is.null(object@pricePre) && all(!is.na(object@pricePre))) {
        result <- callNextMethod()
        return(result)
      }

      if (party) {
        if (index == "paasche") {
          shares <- calcShares(object, preMerger = FALSE)
        } else {
          shares <- calcShares(object, preMerger = TRUE)
        }


        isParty <- rowSums(abs(object@ownerPost - object@ownerPre)) > 0
        priceDelta <- priceDelta[isParty]
        shares <- shares[isParty]
      }


      return(sum(priceDelta * shares, na.rm = TRUE))
    }

    ownerPost <- .retention_owner_bertrand(object@ownerPost,
                                           getRetention(object, FALSE))

    nprods <- length(object@shares)
    if (missing(subset)) {
      subset <- rep(TRUE, nprods)
    }

    if (!is.logical(subset) || length(subset) != nprods) {
      stop("'subset' must be a logical vector the same length as 'shares'")
    }


    ## Define system of FOC as a function of priceDelta
    FOC <- function(priceDelta) {
      object@priceDelta <- exp(priceDelta) - 1

      sharePost <- calcShares(object, FALSE)
      elastPost <- t(elast(object, FALSE))
      marginPost <- calcMargins(object, FALSE)


      thisFOC <- sharePost * diag(ownerPost) + as.vector((elastPost * ownerPost) %*% (sharePost * marginPost))
      thisFOC[!subset] <- sharePost[!subset]
      return(thisFOC)
    }


    ## Find price changes that set FOCs equal to 0
    ## Try nleqslv first, fallback to BBsolve
    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(object@priceStart, FOC,
      method = "Broyden",
      control = list(
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    if (minResult$termcd > 2) {
      minResult <- BBsolve(object@priceStart, FOC, quiet = TRUE, control = object@control.equ)
      priceDelta_solution <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBsolve' reports: '", minResult$message, "'")
      }
    } else {
      priceDelta_solution <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }

    if (isMax) {
      hess <- genD(FOC, priceDelta_solution) # compute the numerical approximation of the FOC hessian at optimium
      hess <- hess$D[, 1:hess$p]


      if (any(eigen(hess)$values > 0)) {
        warning("Hessian of first-order conditions is not positive definite. Price vector may not maximize profits. Consider rerunning 'calcPrices' using different starting values")
      }
    }

    deltaPrice <- exp(priceDelta_solution) - 1
    names(deltaPrice) <- object@labels

    if (levels) {
      deltaPrice <- calcPrices(object, FALSE) - calcPrices(object, TRUE)
    }

    if (market) {
      sharePost <- calcShares(object, FALSE, ...)
      sharePost <- sharePost / sum(sharePost, na.rm = TRUE)

      deltaPrice <- sum(deltaPrice * sharePost, na.rm = TRUE)
    }


    return(deltaPrice)
  }
)


#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Auction2ndLogit",
  definition = function(object, levels = TRUE, market = FALSE, party = FALSE, exAnte = ifelse(market, TRUE, FALSE), ...) {
    output <- object@output

    if (all(!is.na(object@pricePre)) || !levels) {
      result <- callNextMethod()
      return(result)
    }

    subset <- object@subset

    mcDelta <- .auction_effective_cost_delta(object)


    if (exAnte || market || party) {
      sharesPost <- calcShares(object, preMerger = FALSE)
      mcDelta <- mcDelta * sharesPost
    }

    result <- calcMargins(object, preMerger = FALSE, exAnte = exAnte) + mcDelta -
      calcMargins(object, preMerger = TRUE, exAnte = exAnte)

    if (!output) result <- -1 * result

    if (market) result <- sum(result, na.rm = TRUE)
    if (party) {
      isParty <- rowSums(abs(object@ownerPost - object@ownerPre)) > 0
      result <- sum(result[isParty], na.rm = TRUE)
    }


    if (!market && !party) names(result) <- object@labels

    return(result)
  }
)
