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
#' @param isMax If TRUE, report that local profit curvature is unavailable for AIDS price changes. Default is FALSE.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded. Default is a
#' length k vector of TRUE.
#' @param exAnte For second-score Logit and CES auctions, FALSE (default)
#'   compares conditional payments. TRUE weights payments by each period's
#'   win probabilities and sums expected transfers for aggregate comparisons.
#' @param ... Additional values that may be used to change the default values of the non-linear
#' equation solver.
#'
#' @return For ordinary product price methods, a vector of product
#'   changes or an aggregate index. Inactive or unmatched products can
#'   yield missing values. The ordinary proportional method returns
#'   missing product changes for nonpositive baseline prices.
#' @seealso See \dQuote{Market calibration and merger simulation} in \code{vignette("Workflow", package = "antitrust")}.
#' \code{\link{calcPrices}}, \code{\link{calcPriceDeltaHypoMon}},
#'   \code{\link{summary-methods}}
#' @details This comparison requires a solved proposal. With a fitted
#'   market, first call \code{\link{simulate}} on the fit and the counterfactual.
#' For level indices, weights sum to one within the selected basket of
#' comparable products. An empty basket has no mean. Expected auction
#' transfers count inactive bids as zero in the aggregate.
#' Without transaction prices, second-score Logit defaults to conditional
#' changes in price units. Proportional changes require baseline prices,
#' as do expected payment changes when win probabilities change.
#' @include ParamsMethods.R
#' @keywords methods
NULL

setGeneric(
  name = "calcPriceDelta",
  def = function(object, levels = FALSE, market = FALSE, party = FALSE, isMax = FALSE, index = c("paasche", "laspeyres"), ...) {
    standardGeneric("calcPriceDelta")
  }, signature = "object"
)

.price_parties <- function(object) {
  rowSums(abs(ownerToMatrix(object, FALSE) - ownerToMatrix(object, TRUE))) > 0
}

.basket_mean <- function(delta, weights, keep) {
  if (!any(keep) || sum(weights[keep]) <= 0) return(NA_real_)
  weighted.mean(delta[keep], weights[keep])
}

.ordinary_price_delta <- function(object, levels = FALSE, market = FALSE, party = FALSE,
                        index = c("paasche", "laspeyres"), ...) {
    index <- match.arg(index)
    
    pricePre <- object@pricePre
    pricePost <- object@pricePost
    
    # A numerical starting price does not make an entrant comparable.
    previous <- attr(object, "antitrust_subset_pre", exact = TRUE)
    if (length(previous) == length(pricePre)) pricePre[!previous] <- NA_real_
    if ("subset" %in% methods::slotNames(object) && length(object@subset) == length(pricePost))
      pricePost[!object@subset] <- NA_real_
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
    
    if (market || party) {
      weights <- calcShares(object, preMerger = index == "laspeyres", revenue = FALSE, ...)
      keep <- is.finite(pricePre) & is.finite(pricePost) & is.finite(weights)
      if (party) keep <- keep & .price_parties(object)
      if (levels) return(.basket_mean(priceDelta, weights, keep))
      num <- .basket_mean(pricePost, weights, keep)
      den <- .basket_mean(pricePre, weights, keep)
      if (!is.finite(den) || abs(den) < sqrt(.Machine$double.eps)) {
        warning("Aggregate pre-merger price index is zero or too close to zero; returning NA")
        return(NA_real_)
      }
      return(num / den - 1)
    }
    return(priceDelta)
  }

## Method to compute price changes
#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Antitrust",
  definition = .ordinary_price_delta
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

    if (isMax) .eq_unavailable_max(object)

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


.auction_price_delta <- function(object, levels = all(is.na(object@prices)), market = FALSE, party = FALSE,
                        index = c("paasche", "laspeyres"), exAnte = FALSE, ...) {
    index <- match.arg(index)
    pre <- object@pricePre
    post <- object@pricePost
    no_price <- all(is.na(object@prices))
    if (no_price && !levels)
      stop("A proportional change requires baseline prices.")
    if (!no_price && !exAnte)
      return(.ordinary_price_delta(object, levels, market, party, index, ...))

    eligible <- rep(TRUE, length(pre))
    if (party) eligible <- .price_parties(object)
    q0 <- calcShares(object, TRUE)
    q1 <- calcShares(object, FALSE)
    previous <- attr(object, "antitrust_subset_pre", exact = TRUE)
    if (market || party) {
      if (!is.null(previous)) q0[!previous] <- 0
      q1[!object@subset] <- 0
    }
    if (no_price) {
      # Cost changes are additive in Logit. A change in the chance of
      # winning also multiplies the unobserved baseline payment.
      sign <- if (object@output) 1 else -1
      delta <- .auction_effective_cost_delta(object) +
        sign * (calcMargins(object, FALSE) - calcMargins(object, TRUE))
      if (exAnte) {
        if (any(eligible & abs(q1 - q0) > 16 * .Machine$double.eps, na.rm = TRUE))
          stop("Expected payment changes with different win shares require baseline prices.")
        delta <- delta * q1
      }
    } else {
      pre <- pre * q0
      post <- post * q1
      if (market || party) {
        if (!is.null(previous)) pre[!previous] <- 0
        post[!object@subset] <- 0
      }
      delta <- post - pre
    }

    if (market || party) {
      if (!exAnte) {
        w <- if (index == "paasche") q1 else q0
        return(.basket_mean(delta, w, eligible & is.finite(delta) & is.finite(w)))
      }
      # Expected payments already contain the win probabilities.
      if (!any(eligible)) return(NA_real_)
      if (levels) return(sum(delta[eligible]))
      base <- sum(pre[eligible])
      if (!is.finite(base) || base <= 0) return(NA_real_)
      return(sum(post[eligible]) / base - 1)
    }
    if (!levels) delta <- ifelse(pre > 0, post / pre - 1, NA_real_)
    if (!is.null(previous)) delta[!previous] <- NA_real_
    delta[!object@subset] <- NA_real_
    names(delta) <- object@labels
    delta
  }

#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Auction2ndLogit",
  definition = .auction_price_delta
)

#' @rdname PriceDelta-Methods
#' @export
setMethod(
  f = "calcPriceDelta",
  signature = "Auction2ndCES",
  definition = .auction_price_delta
)
