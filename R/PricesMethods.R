#' @title Equilibrium and expected transaction prices
#' @name Prices-Methods
#' @docType methods
#' @aliases calcPrices,ANY-method calcPrices,Auction2ndCap-method calcPrices,Cournot-method calcPrices,Linear-method calcPrices,Logit-method calcPrices,LogitBLP-method calcPrices,LogLin-method calcPrices,AIDS-method calcPrices,LogitCap-method calcPrices,Auction2ndLogit-method calcPrices,BargainingBLP-method calcPrices
#'
#' @description Calculate the price implied by the model in the requested
#'   market. For Bertrand competition this means solving for prices that
#'   maximize each firm's profit given rival prices. For homogeneous Cournot
#'   competition the market price follows from total output. In an auction
#'   the reported price is an expected payment, whose interpretation depends
#'   on whether it is conditional on winning.
#' @param object An \code{AntitrustFit} for the baseline market, or a
#'   model result for the selected pre- or post-merger state.
#' @param preMerger TRUE (default) for baseline state, FALSE for counterfactual state.
#' @param exAnte For auction methods, TRUE weights transaction prices by
#'   win probabilities. FALSE gives the expected price conditional on the
#'   seller or product winning. The default is TRUE for \code{Auction2ndCap}
#'   and FALSE for differentiated second-score methods.
#' @param subset Optional logical vector of active products for methods
#'   accepting it. The baseline and scenario masks are model-specific.
#' @param isMax If TRUE (default FALSE), applicable methods check whether
#'   the calculated prices locally maximize profits.
#' @param ... Arguments forwarded by the specific method. Several
#'   price-setting methods use these for the \code{\link[BB]{BBsolve}}
#'   fallback, while primary solver controls are stored in the model.
#' @return A named vector in the same price units as the model. General
#'   Cournot/Stackelberg prices are one per product, not per plant. The
#'   AIDS method returns missing price levels if prices were not supplied.
#'
#' @details \code{calcPrices()} can solve again using the model's state and
#'   solver settings, including on a fit specified with an observed baseline.
#'   \code{\link{calcPriceDelta}} compares the stored prices of a simulation. An inactive product can have an
#'   \code{NA} level. For signed input-market rates, price differences in
#'   levels remain interpretable even when proportional changes cannot be
#'   calculated.
#' @seealso \code{\link{calcPriceDelta}}, \code{\link{calcMargins}},
#'   \code{\link{simulate}}, \code{\link{calcPricesHypoMon}}
#' @details Pass an \code{\linkS4class{AntitrustFit}} to evaluate the
#'   baseline with the underlying model's usual options. For post-merger
#'   outcomes, use the model returned by \code{\link{simulate}}.
#' @include AuctionCapMethods.R
#' @include BargainingClasses.R
#' @keywords methods
NULL
setGeneric(
  name = "calcPrices",
  def = function(object, ...) {
    standardGeneric("calcPrices")
  }
)
# The Bertrand update uses the diagonal and cross-product split of
# Morrow and Skerlos (2011). Other conduct uses its own margin equation.
# Solve the post-policy level FOCs on the active products. NULL requests a
# retry by the model's ordinary solver at the caller's original starting price.
.zeta_prices <- function(model, inherited_bargaining = FALSE) {
    active <- model@subset
    cost <- model@mcPost[active]
    start <- model@priceStart[active]
    tol <- model@control.equ$tol
    if (!is.na(model@normIndex) || any(!is.finite(c(cost, start))) ||
        length(tol) != 1L || !is.finite(tol) || tol <= 0) return(NULL)

    family <- class(model)[[1L]]
    ces <- family %in% c("CES", "MonComCES", "CESCournot", "BargainingCES")
    if (ces && (any(cost <= 0) || any(start <= 0))) return(NULL)
    owner <- model@ownerPost[active, active, drop = FALSE]
    retention <- getRetention(model, FALSE)[active]
    owner <- if (family == "BargainingLogit") {
        t(.retention_owner_bargaining_logit(owner, retention))
    } else .retention_owner_bertrand(owner, retention)
    if (family %in% c("BargainingLogit", "BargainingCES", "BargainingBLP")) {
        power <- model@bargpowerPost[active]
        if (any(!is.finite(power) | power < 0 | power >= 1)) return(NULL)
    }
    if (any(!is.finite(owner)) || any(diag(owner) != 1)) return(NULL)
    alpha <- model@slopes$alpha
    gamma <- model@slopes$gamma
    intercept <- model@slopes$meanval[active]
    outside <- model@priceOutside
    limit <- model@control.equ$maxit
    if (!length(limit) || is.na(limit) || limit < 1L) limit <- 100L
    limit <- min(limit, 100L)

    certify <- function(price) {
        if (any(!is.finite(price)) || (ces && any(price <= 0))) return(NULL)
        result <- rep(NA_real_, length(active))
        names(result) <- model@labels
        result[active] <- price
        model@pricePost <- result
        # Independently evaluate the existing model-specific level margin, also
        # catching roots near singular derivatives and inaccurate iteration limits.
        implied <- calcMargins(model, FALSE, level = TRUE)[active]
        margin <- if (model@output) price - cost else cost - price
        if (any(!is.finite(implied)) || max(abs(margin - implied)) > min(tol, 1e-7))
            return(NULL)
        result
    }

    # Flat MonCom holds the demand index fixed, giving a direct price solution.
    if (family == "MonComLogit") {
        price <- cost - 1 / alpha
    } else if (family == "MonComCES") {
        price <- cost / (1 - 1 / gamma)
    } else {
        if (inherited_bargaining) {
            update <- function(p) {
                model@pricePost[active] <- p
                margin <- calcMargins(model, FALSE, level = TRUE)[active]
                cost + (if (model@output) margin else -margin)
            }
        } else if (family %in% c("LogitBLP", "MonComBLP", "BargainingBLP")) {
            slopes <- model@slopes$alphas
            if ((model@output && any(slopes >= 0)) ||
                (!is.null(model@slopes$sigmaNest) && model@slopes$sigmaNest != 1))
                return(NULL)
            weights <- .blp_draw_weights(model, length(slopes))
            update <- function(p) {
                model@pricePost[active] <- p
                prob <- calcShares(model, FALSE, aggregate = FALSE)[active, , drop = FALSE]
                weighted <- sweep(prob, 2L, weights * slopes, "*")
                direct <- rowSums(weighted)
                # Mixed-sign quadrature nodes can still give an upward-sloping
                # integrated input supply. The level markdown uses this derivative.
                if (!model@output && any(!is.finite(direct) | direct <= 0))
                    return(rep(NA_real_, length(p)))
                share <- as.vector(prob %*% weights)
                if (family == "MonComBLP") return(cost - share / direct)
                cross <- tcrossprod(weighted, prob)
                if (family == "BargainingBLP") {
                    # Removing i reallocates product j's share by s_j*s_i/(1-s_i)
                    # for each draw. Integrate before applying the bargaining weight.
                    odds <- prob / (1 - prob)
                    weighted_odds <- sweep(odds, 2L, weights, "*")
                    surplus <- as.vector(log1p(-prob) %*% (weights / slopes))
                    buyer <- (power / (1 - power)) * share / surplus
                    direct <- direct - buyer * rowSums(weighted_odds)
                    cross <- cross - buyer * tcrossprod(weighted_odds, prob)
                }
                cost + (as.vector((owner * cross) %*% (p - cost)) - share) / direct
            }
        } else if (ces) {
            if (family == "CESCournot" && !model@output) return(NULL)
            update <- function(p) {
                weight <- intercept * (p / outside) ^ (1 - gamma)
                revenue_share <- weight / (1 + sum(weight))
                # The CES Bertrand FOC is linear in own Lerner index
                # conditional on the portfolio's revenue-weighted markups.
                lerner <- if (family == "CESCournot") {
                    # Recompute the inverse-Jacobian term at every trial price.
                    coefficient <- .ces_cournot_coefficient(gamma, sum(revenue_share))
                    1 / gamma + coefficient * as.vector(owner %*% revenue_share)
                } else {
                    # CES bargaining scales each product's Bertrand margin.
                    # Undo its own scale inside the portfolio sum, then
                    # apply the receiving product's scale to the update.
                    scale <- if (family == "BargainingCES") 1 - power else 1
                    scale * (1 + (gamma - 1) * as.vector(owner %*%
                        (revenue_share * (1 - cost / p) / scale))) / gamma
                }
                cost / (1 - lerner)
            }
        } else {
            update <- function(p) {
                odds <- exp(intercept + alpha * (p - outside))
                if (family == "LogitCournot") {
                    # Inverse demand gives markup proportional to one plus
                    # firm share divided by outside share. Dampen this update.
                    candidate <- cost - (1 + as.vector(owner %*% odds)) / alpha
                    return((p + candidate) / 2)
                }
                share <- odds / (1 + sum(odds))
                direct <- -1 / alpha
                if (family == "BargainingLogit") {
                    # The disagreement surplus and diversion enter the Nash
                    # condition before adding the other owned products.
                    disagreement <- log1p(-share)
                    direct <- disagreement / (alpha * (power / (1 - power) *
                        share / (1 - share) - disagreement))
                }
                cost + direct + as.vector(owner %*% (share * (p - cost)))
            }
        }
        price <- start
        for (iteration in seq_len(limit)) {
            candidate <- update(price)
            if (any(!is.finite(candidate)) || (ces && any(candidate <= 0))) return(NULL)
            change <- max(abs(candidate - price))
            price <- candidate
            if (change <= tol || iteration == limit) {
                accepted <- certify(price)
                if (!is.null(accepted)) return(accepted)
            }
        }
        return(NULL)
    }
    certify(price)
}

#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Cournot",
  definition = function(object, preMerger = TRUE) {
    if (preMerger) {
      quantities <- object@quantityPre
    } else {
      quantities <- object@quantityPost
    }
    intercepts <- object@intercepts
    slopes <- object@slopes
    mktQuant <- colSums(quantities, na.rm = TRUE)
    prices <- ifelse(object@demand == "linear",
      intercepts + slopes * mktQuant,
      exp(intercepts) * mktQuant^slopes
    )
    names(prices) <- object@labels[[2]]
    return(prices)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Auction2ndCap",
  definition = function(object, preMerger = TRUE, exAnte = TRUE) {
    val <- calcProducerSurplus(object, preMerger = preMerger, exAnte = exAnte) + calcMC(object, preMerger = preMerger, exAnte = exAnte)
    names(val) <- object@labels
    return(val)
  }
)
# With no outside option, Cournot markups depend on portfolio shares
# relative to one inside product k. For common retention within each firm,
# let t_f = S_f / s_k. All products of f have p_i = c_i - (1+t_f)/alpha.
# Logit odds give log(t_f) + t_f = log(sum_i exp(v_i-v_k +
# alpha*(c_i-c_k))) + t_owner(k). The reference firm's t is explicit.
.cournot_reference_prices <- function(object, pre, active, cost, owner) {
    k <- match(object@normIndex, which(active))
    if (is.na(k)) stop("Logit Cournot requires an active reference product")
    w <- owner[active, active, drop = FALSE]
    if (any(!w %in% c(0, 1)) || any(diag(w) != 1)) return(NULL)
    group <- max.col(w, ties.method = "first")
    if (!all(w == outer(group, group, "=="))) return(NULL)
    firms <- split(seq_along(group), group)
    r <- getRetention(object, pre)[active]
    if (any(r != r[group])) return(NULL)
    a <- object@slopes$alpha
    v <- object@slopes$meanval[active]
    cost <- cost[active]
    z <- v - v[k] + a * (cost - cost[k])
    ref <- sum(exp(z[group == group[k]]))
    if (!is.finite(ref)) stop("Logit Cournot reference portfolio odds overflow")
    prices <- cost
    for (i in firms) {
        if (k %in% i) {
            ratio <- ref
        } else {
            high <- max(z[i])
            rhs <- ref + high + log(sum(exp(z[i] - high)))
            # Solve in log coordinates so tiny portfolio shares stay positive.
            log_ratio <- stats::uniroot(function(x) x + exp(x) - rhs,
                lower = min(rhs, 0) - 1, upper = log(max(rhs, 1)) + 1,
                tol = 1e-13)$root
            ratio <- exp(log_ratio)
        }
        prices[i] <- cost[i] - (1 + ratio) / a
    }
    prices
}

#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Logit",
  definition = function(object, preMerger = TRUE, isMax = FALSE, subset, ...) {
    output <- object@output


    priceStart <- object@priceStart
    outSign <- ifelse(output, -1, 1)
    nprods <- length(object@shares)

    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
    }

    if (missing(subset)) {
      subset <- if (preMerger) rep(TRUE, nprods) else object@subset
      if (preMerger && (methods::is(object, "LogitNests") || class(object)[1L] %in% .combination_classes)) {
        active_pre <- attr(object, "antitrust_subset_pre", exact = TRUE)
        if (!is.null(active_pre)) subset <- active_pre
      }
    }
    if (!is.logical(subset) || length(subset) != nprods || !any(subset)) {
      stop("'subset' must be a logical vector the same length as 'shares' with at least one TRUE value")
    }

    ## A homogeneous CES market with no outside good has constant total
    ## revenue.  If one firm owns every product, its Bertrand profit is
    ## unbounded above and there is no finite price equilibrium.  Returning a
    ## very large stalled price vector is more dangerous than a clear error.
    owner_check <- if (preMerger) object@ownerPre else object@ownerPost
    plain_ces <- class(object)[1] %in% c("CES", "CESNests")
    if (plain_ces && object@output && !is.na(object@normIndex) &&
      all(owner_check[subset, subset, drop = FALSE] == 1)) {
      stop("CES demand without an outside good has no finite Bertrand equilibrium when one firm owns every product.")
    }


    priceStart <- priceStart[subset]


    priceEst <- rep(NA, nprods)

    FOC <- function(priceCand) {
      thisPrice <- priceEst
      thisPrice[subset] <- priceCand
      if (preMerger) {
        object@pricePre <- thisPrice
        mc <- object@mcPre[subset]
      } else {
        object@pricePost <- thisPrice
        mc <- object@mcPost[subset]
      }

      if (output) {
        margins <- priceCand - mc
      } else {
        margins <- mc - priceCand
      }

      predMargin <- calcMargins(object, preMerger, level = TRUE)[subset]

      thisFOC <- margins - predMargin
      return(thisFOC)
    }


    reference_cournot <- methods::is(object, "LogitCournot") && !is.na(object@normIndex)
    if (reference_cournot) {
      candidate <- .cournot_reference_prices(object, preMerger, subset, mc, owner)
      if (!is.null(candidate)) {
        residual <- FOC(candidate)
        if (any(!is.finite(residual)) || max(abs(residual)) > 1e-7)
          stop("Logit Cournot reference-price solution failed its margin equations")
        k <- object@normIndex
        if (!preMerger && any(owner[k, subset] != object@ownerPre[k, subset])) {
          warning("Logit Cournot without an outside good: ownership changes the ",
                  "reference product's portfolio. Prices can be highly sensitive ",
                  "to this normalization. Check the reference choice and fitted margins.",
                  call. = FALSE)
        }
        if (isMax) .eq_warn_max(object, candidate, preMerger, subset)
        priceEst[subset] <- candidate
        names(priceEst) <- object@labels
        return(priceEst)
      }
    }

    ## CES powers can admit spurious negative-price algebraic roots (in
    ## particular for integer gamma). With positive output costs, a valid
    ## interior price is positive. Solve its level FOCs in log coordinates
    ## rather than accepting a negative root after a portfolio merger.
    positive_ces <- methods::is(object, "CES") && output &&
      all(is.finite(mc[subset]) & mc[subset] > 0)
    solve_foc <- FOC
    solve_start <- priceStart
    if (positive_ces) {
      solve_start <- log(pmax(priceStart, mc[subset], .Machine$double.eps^0.25))
      solve_foc <- function(log_prices) {
        if (any(!is.finite(log_prices)) || any(abs(log_prices) > 100)) {
          return(rep(1e6, length(log_prices)))
        }
        p <- exp(log_prices)
        FOC(p) / pmax(p, 1)
      }
    }
    ## Find price changes that set FOCs equal to 0
    ## Try nleqslv first (faster, more reliable for smooth FOCs)
    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(solve_start, solve_foc,
      method = "Broyden",
      control = list(
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    ## Fallback to BBsolve if nleqslv fails
    if (minResult$termcd > 2) {
      minResult <- BBsolve(solve_start, solve_foc, quiet = TRUE, control = object@control.equ, ...)
      priceEst_solution <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBsolve' reports: '", minResult$message, "'")
      }
    } else {
      priceEst_solution <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }
    if (reference_cournot) {
      residual <- FOC(priceEst_solution)
      if (any(!is.finite(residual)) || max(abs(residual)) > 1e-7)
        stop("Logit Cournot failed to solve the reference-product margin equations")
    }
    if (positive_ces) {
      priceEst_solution <- exp(priceEst_solution)
      residual <- FOC(priceEst_solution) / pmax(priceEst_solution, 1)
      if (any(!is.finite(priceEst_solution)) || any(priceEst_solution <= 0) ||
          any(!is.finite(residual)) || max(abs(residual)) > 1e-7) {
        stop("CES pricing failed to find a positive equilibrium with a small level-FOC residual")
      }
    }
    if (isMax) .eq_warn_max(object, priceEst_solution, preMerger, subset)
    priceEst[subset] <- priceEst_solution

    names(priceEst) <- object@labels
    return(priceEst)
  }
)


#' CES Cournot solves a positive-price interior equilibrium. If high
#' product-level retention differences require a boundary quantity or
#' endogenous product exit, the method reports that no valid interior root
#' was found; callers can specify an explicit product subset.
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "CESCournot",
  definition = function(object, preMerger = TRUE, isMax = FALSE, subset, ...) {
    n <- length(object@shares)
    if (missing(subset)) subset <- if (preMerger) rep(TRUE, n) else object@subset
    if (!is.logical(subset) || length(subset) != n || !any(subset)) {
      stop("'subset' must select at least one product.")
    }
    mc <- if (preMerger) object@mcPre else object@mcPost
    if (any(!is.finite(mc[subset]))) {
      stop("CES Cournot has non-finite effective costs.")
    }
    residual <- function(prices) {
      if (length(prices) != sum(subset) || any(!is.finite(prices)) ||
          any(prices <= 0)) return(rep(1e6, sum(subset)))
      candidate <- rep(NA_real_, n)
      candidate[subset] <- prices
      trial <- object
      if (preMerger) trial@pricePre <- candidate else trial@pricePost <- candidate
      margin <- try(calcMargins(trial, preMerger, level = TRUE)[subset],
                    silent = TRUE)
      if (inherits(margin, "try-error") || any(!is.finite(margin))) {
        return(rep(1e6, sum(subset)))
      }
      # calcMargins reports a positive markdown for an input market.
      realized <- if (object@output) prices - mc[subset] else mc[subset] - prices
      (realized - margin) / pmax(prices, 1)
    }
    if (.mixed_firm_retention(object, preMerger, subset)) {
      start <- if (!preMerger && all(is.finite(object@pricePre[subset]))) {
        object@pricePre[subset]
      } else object@priceStart[subset]
      start <- pmax(start, .Machine$double.eps^0.25)
      foc <- function(z) {
        if (any(!is.finite(z)) || any(z > 100)) {
          return(rep(1e6, length(z)))
        }
        residual(exp(z))
      }
      maxit <- as.integer(object@control.equ$maxit)
      if (length(maxit) != 1L || !is.finite(maxit) || maxit < 1L) maxit <- 300L
      tol <- object@control.equ$tol
      if (length(tol) != 1L || !is.finite(tol) || tol <= 0) tol <- 1e-10
      solution <- try(nleqslv::nleqslv(log(start), foc,
          control = list(ftol = tol, maxit = maxit)), silent = TRUE)
      z <- if (inherits(solution, "try-error")) log(start) else solution$x
      if (any(!is.finite(foc(z))) || max(abs(foc(z))) > 1e-8) {
        alternative <- try(BB::BBsolve(z, foc,
            control = list(tol = tol, maxit = maxit), quiet = TRUE),
            silent = TRUE)
        if (!inherits(alternative, "try-error") &&
            all(is.finite(alternative$par)) &&
            max(abs(foc(alternative$par))) < max(abs(foc(z)))) {
          z <- alternative$par
        }
      }
      prices <- rep(NA_real_, n)
      prices[subset] <- exp(z)
      if (isMax) .eq_unavailable_max(object)
    } else {
      prices <- callNextMethod(object, preMerger = preMerger,
                              isMax = isMax, subset = subset, ...)
    }
    if (any(!is.finite(prices[subset])) || any(prices[subset] <= 0) ||
        max(abs(residual(prices[subset]))) > 1e-7) {
      stop("CES Cournot failed to find a valid positive interior equilibrium; a boundary or product-exit solution may be required.")
    }
    names(prices) <- object@labels
    prices
  }
)

#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Auction2ndLogit",
  definition = function(object, preMerger = TRUE, exAnte = FALSE) {
    nprods <- length(object@shares)
    output <- object@output

    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
    }
    margins <- calcMargins(object, preMerger, exAnte = FALSE)

    if (output) {
      prices <- margins + mc
    } else {
      prices <- mc - margins
    }

    if (exAnte) {
      prices <- prices * calcShares(object, preMerger = preMerger, revenue = FALSE)
    }
    names(prices) <- object@labels
    return(prices)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Auction2ndCES",
  definition = function(object, preMerger = TRUE, exAnte = FALSE) {
    nprods <- length(object@shares)
    output <- object@output

    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
      subset <- rep(TRUE, nprods)
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
      subset <- object@subset
    }

    priceStart <- object@priceStart
    if (!preMerger) {
      cand <- object@pricePre
      if (length(cand) == nprods && all(is.finite(cand))) priceStart <- cand
    }
    priceStart <- priceStart[subset]

    FOC <- function(priceCand) {
      if (preMerger) {
        object@pricePre[subset] <- priceCand
      } else {
        object@pricePost[subset] <- priceCand
      }
      margins_prop <- calcMargins(object, preMerger, exAnte = FALSE, level = FALSE)[subset]

      if (output) {
        return(priceCand - mc[subset] / (1 - margins_prop))
      } else {
        return(priceCand - mc[subset] / (1 + margins_prop))
      }
    }

    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(priceStart, FOC,
      method = "Broyden",
      control = list(
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    if (minResult$termcd > 2) {
      minResult <- BBsolve(priceStart, FOC, quiet = TRUE, control = object@control.equ)
      priceEst_solution <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBsolve' reports: '", minResult$message, "'")
      }
    } else {
      priceEst_solution <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }

    prices <- rep(NA, nprods)
    prices[subset] <- priceEst_solution

    if (exAnte) {
      prices <- prices * calcShares(object, preMerger = preMerger, revenue = FALSE)
    }
    names(prices) <- object@labels
    return(prices)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "LogitCap",
  definition = function(object, preMerger = TRUE, isMax = FALSE, subset, ...) {
    output <- object@output
    # We'll pick a robust starting vector after we know nprods; default to priceStart
    priceStart <- object@priceStart
    # For post-merger, provide a stronger starting point from pre-merger prices
    priceStart <- if (preMerger) object@priceStart else object@pricePre
    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
      capacities <- object@capacitiesPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
      capacities <- object@capacitiesPost
    }
    nprods <- length(object@shares)
    # For post-merger, prefer pre-merger prices if available and finite; otherwise fall back
    if (!preMerger) {
      cand <- object@pricePre
      if (length(cand) == nprods && all(is.finite(cand))) {
        priceStart <- cand
      }
    }
    if (missing(subset)) {
      subset <- rep(TRUE, nprods)
    }
    if (!is.logical(subset) || length(subset) != nprods) {
      stop("'subset' must be a logical vector the same length as 'shares'")
    }
    if (any(!subset)) {
      owner <- owner[subset, subset]
      mc <- mc[subset]
      priceStart <- priceStart[subset]
      capacities <- capacities[subset]
    }
    owner <- .retention_owner_bertrand(owner,
                                      getRetention(object, preMerger)[subset])
    priceEst <- rep(NA, nprods)
    ## Define system of FOC as a function of prices
    FOC <- function(priceCand) {
      if (preMerger) {
        object@pricePre[subset] <- priceCand
      } else {
        object@pricePost[subset] <- priceCand
      }

      quantities <- calcQuantities(object, preMerger = preMerger)
      quantities <- quantities[subset]
      if (output) {
        margins <- 1 - mc / priceCand
        revenues <- calcShares(object, preMerger = preMerger,
                               revenue = TRUE)[subset]
        elasticities <- elast(object, preMerger)[subset, subset]
        thisFOC <- revenues * diag(owner) +
          as.vector((t(elasticities) * owner) %*% (margins * revenues))
      } else {
        shares <- calcShares(object, preMerger = preMerger,
                             revenue = FALSE)[subset]
        demand_jacobian <- object@mktSize * object@slopes$alpha *
          (diag(shares, length(shares)) - tcrossprod(shares))
        thisFOC <- quantities -
          as.vector((t(demand_jacobian) * owner) %*% (mc - priceCand))
      }
      constraint <- ifelse(is.finite(capacities), (quantities - capacities) / object@insideSize, 0)
      ## Fischer-Burmeister complementarity residual for finite capacities.
      ## A positive infinite capacity is the unconstrained-product sentinel,
      ## so those products must retain the ordinary FOC rather than a
      ## complementarity residual with a zero placeholder constraint.
      finite_capacity <- is.finite(capacities)
      complementarity <- thisFOC + constraint +
        sqrt(thisFOC^2 + constraint^2)
      measure <- ifelse(finite_capacity, complementarity, thisFOC)
      return(measure)
    }
    ## Find price changes that set FOCs equal to 0
    ## Try nleqslv first (faster for smooth FOCs); fallback to BBsolve for non-smooth constraints
    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(priceStart, FOC,
      method = "Broyden",
      control = list(
        # Signed input rates can stagnate before the level FOCs reach ftol.
        xtol = if (output) 1e-8 else 1e-10,
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    if (minResult$termcd > 2) {
      bb_control <- object@control.equ
      bb_control$price_domain <- NULL
      minResult <- BBsolve(priceStart, FOC, quiet = TRUE, control = bb_control, ...)
      priceEst_solution <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBsolve' reports: '", minResult$message, "'")
      }
    } else {
      priceEst_solution <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }
    if (any(!is.finite(priceEst_solution))) {
      stop("'calcPrices' returned non-finite LogitCap prices; no valid equilibrium was found.")
    }
    signed_input <- !isTRUE(object@output) &&
      identical(object@control.equ$price_domain, "real")
    if (!signed_input && any(priceEst_solution <= 0)) {
      if (!isTRUE(object@output)) {
        i <- which.min(priceEst_solution)
        stop(structure(list(
          message = "Input LogitCap equilibrium has a nonpositive rate; use price_domain = 'real' to retain signed rates.",
          call = NULL, category = "positive_domain_violation",
          price_domain = "positive", minimum_rate = priceEst_solution[[i]],
          minimum_product = as.character(object@labels[which(subset)[[i]]]),
          preMerger = preMerger),
          class = c("antitrust_price_domain_error", "error", "condition")))
      }
      stop("'calcPrices' returned non-positive or non-finite LogitCap prices; no valid equilibrium was found.")
    }
    priceEst[subset] <- priceEst_solution
    names(priceEst) <- object@labels
    if (isMax) .eq_warn_max(object, priceEst_solution, preMerger, subset)
    return(priceEst)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "Linear",
  definition = function(object, preMerger = TRUE, subset, ...) {
    slopes <- object@slopes
    intercept <- object@intercepts
    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
    }
    nprods <- length(object@quantities)
    if (missing(subset)) {
      subset <- rep(TRUE, nprods)
    }
    if (!is.logical(subset) || length(subset) != nprods) {
      stop("'subset' must be a logical vector the same length as 'quantities'")
    }
    owner <- .retention_owner_bertrand(owner,
                                      getRetention(object, preMerger))

    ## First try the closed-form Bertrand FOC solution for linear demand.
    analytic <- try(
      solve((slopes * diag(owner)) + (t(slopes) * owner)) %*%
        ((t(slopes) * owner) %*% mc - (intercept * diag(owner))),
      silent = TRUE
    )

    if (!any(class(analytic) == "try-error")) {
      prices <- as.vector(analytic)
      quantities <- as.vector(intercept + slopes %*% prices)

      if (all(subset) && all(is.finite(prices)) && all(quantities >= -1e-8, na.rm = TRUE)) {
        names(prices) <- object@labels
        return(prices)
      }
    }

    FOC <- function(priceCand) {
      if (preMerger) {
        object@pricePre <- priceCand
      } else {
        object@pricePost <- priceCand
      }
      margins <- priceCand - mc
      quantities <- calcQuantities(object, preMerger)
      thisFOC <- quantities * diag(owner) + (t(slopes) * owner) %*% margins
      thisFOC[!subset] <- quantities[!subset] # set quantity equal to 0 for firms not in subset
      return(as.vector(crossprod(thisFOC)))
    }

    isInterior <- function(priceCand) {
      all(is.finite(priceCand)) &&
        all(as.vector(intercept + slopes %*% priceCand) > 1e-8, na.rm = TRUE)
    }

    candidates <- list(object@priceStart)
    if (!any(class(analytic) == "try-error")) candidates <- c(candidates, list(as.vector(analytic)))
    if (length(object@prices) == nprods) candidates <- c(candidates, list(object@prices))

    targetQuantities <- pmax(as.vector(intercept + slopes %*% object@priceStart), 1e-4)
    feasibleFromQuantities <- try(as.vector(solve(slopes, targetQuantities - intercept)), silent = TRUE)
    if (any(class(feasibleFromQuantities) == "try-error")) {
      feasibleFromQuantities <- as.vector(MASS::ginv(slopes) %*% (targetQuantities - intercept))
    }
    candidates <- c(candidates, list(feasibleFromQuantities))

    startIndex <- which(vapply(candidates, isInterior, logical(1)))[1]
    if (is.na(startIndex)) {
      stop("Unable to find a feasible starting price vector for constrained linear equilibrium solve")
    }

    minResult <- constrOptim(candidates[[startIndex]], FOC, grad = NULL, ui = slopes, ci = -intercept, ...)
    if (!isTRUE(all.equal(minResult$convergence, 0, check.names = FALSE))) {
      warning("'calcPrices' solver may not have successfully converged.'constrOptim' reports: '", minResult$message, "'")
    }
    prices <- minResult$par
    names(prices) <- object@labels
    return(prices)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "LogLin",
  definition = function(object, preMerger = TRUE, subset, ...) {
    # Use better starting values for post-merger; fallback to priceStart if missing/invalid
    priceStart <- object@priceStart
    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
    }
    nprods <- length(object@quantities)
    if (missing(subset)) {
      subset <- rep(TRUE, nprods)
    }
    if (!is.logical(subset) || length(subset) != nprods) {
      stop("'subset' must be a logical vector the same length as 'quantities'")
    }
    owner <- .retention_owner_bertrand(owner,
                                      getRetention(object, preMerger))
    if (!preMerger) {
      cand <- object@pricePre
      if (length(cand) == nprods && all(is.finite(cand))) priceStart <- cand
    }
    if (object@output && any(diag(object@slopes) >= -1)) {
      stop("LogLin output demand requires every own-price slope to be strictly below -1 for a finite interior price equilibrium.")
    }
    if (object@output && any(!is.finite(mc) | mc <= 0)) {
      stop("LogLin output demand requires strictly positive finite marginal costs for a finite interior price equilibrium.")
    }
    FOC <- function(priceCand) {
      if (preMerger) {
        object@pricePre <- priceCand
      } else {
        object@pricePost <- priceCand
      }
      margins <- 1 - mc / priceCand
      quantities <- calcQuantities(object, preMerger, revenue = TRUE)
      revenues <- priceCand * quantities
      elasticities <- t(elast(object, preMerger))
      thisFOC <- revenues * diag(owner) + as.vector((elasticities * owner) %*% (margins * revenues))
      thisFOC[!subset] <- revenues[!subset] # set quantity equal to 0 for firms not in subset
      return(thisFOC)
    }
    ## Try nleqslv first, fallback to BBsolve
    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(priceStart, FOC,
      method = "Broyden",
      control = list(
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    if (minResult$termcd > 2) {
      minResult <- BBsolve(priceStart, FOC, quiet = TRUE, control = object@control.equ, ...)
      priceEst <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBSolve' reports: '", minResult$message, "'")
      }
    } else {
      priceEst <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }
    names(priceEst) <- object@labels
    return(priceEst)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "AIDS",
  definition = function(object, preMerger = TRUE, ...) {
    ## if(any(is.na(object@prices)){warning("'prices' contains missing values. AIDS can only predict price changes, not price levels")}
    if (preMerger) {
      prices <- object@prices
    } else {
      prices <- object@prices * (1 + object@priceDelta)
    }
    names(prices) <- object@labels
    return(prices)
  }
)
#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "BargainingLogit",
  definition = function(object, preMerger = TRUE, isMax = FALSE, subset, ...) {
    # Better starting values improve convergence for post-merger; guard against missing/NA
    priceStart <- object@priceStart

    alpha <- object@slopes$alpha

    if (preMerger) {
      owner <- object@ownerPre
      mc <- object@mcPre
      barg <- object@bargpowerPre
    } else {
      owner <- object@ownerPost
      mc <- object@mcPost
      barg <- object@bargpowerPost
    }

    barg <- barg / (1 - barg)

    nprods <- length(object@shares)
    if (missing(subset)) {
      subset <- rep(TRUE, nprods)
    }

    if (!is.logical(subset) || length(subset) != nprods) {
      stop("'subset' must be a logical vector the same length as 'shares'")
    }

    # If solving post-merger, try to initialize from pre-merger prices when valid
    if (!preMerger) {
      cand <- object@pricePre
      if (length(cand) == nprods && all(is.finite(cand))) {
        priceStart <- cand
      }
    }

    if (any(!subset)) {
      owner <- owner[subset, subset]
      mc <- mc[subset]
      priceStart <- priceStart[subset]
      barg <- barg[subset]
    }
    owner <- .retention_owner_bargaining_logit(owner,
        getRetention(object, preMerger)[subset])

    priceEst <- rep(NA, nprods)


    ## Define system of FOC as a function of prices
    FOC <- function(priceCand) {
      if (preMerger) {
        object@pricePre[subset] <- priceCand
      } else {
        object@pricePost[subset] <- priceCand
      }


      shares <- calcShares(object, preMerger = preMerger, revenue = FALSE)[subset]
      levelMargin <- if (object@output) {
        priceCand - mc
      } else {
        mc - priceCand
      }
      outSign <- ifelse(object@output, -1, 1)

      elastInv <- owner
      # diag(elastInv) <- -1*diag(elastInv)
      elastInv <- -elastInv * shares
      diag(elastInv) <- diag(owner) + diag(elastInv)

      tmp <- try(solve(t(elastInv)), silent = TRUE)
      if (any(class(tmp) == "try-error")) {
        elastInv <- MASS::ginv(t(elastInv))
      } else {
        elastInv <- tmp
      }

      thisFOC <- levelMargin - elastInv %*% ((log(1 - shares) * diag(owner)) / (-1 * outSign * alpha * (barg * shares / (1 - shares) -
        log(1 - shares))))

      return(as.vector(thisFOC))
    }

    ## Find price changes that set FOCs equal to 0
    ## Try nleqslv first, fallback to BBsolve
    nleqslv_maxit <- as.integer(object@control.equ$maxit)
    if (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1) nleqslv_maxit <- 150L
    minResult <- nleqslv::nleqslv(priceStart, FOC,
      method = "Broyden",
      control = list(
        ftol = object@control.equ$tol,
        maxit = nleqslv_maxit
      )
    )

    if (minResult$termcd > 2) {
      minResult <- BBsolve(priceStart, FOC, quiet = TRUE, control = object@control.equ, ...)
      priceEst_solution <- minResult$par
      if (minResult$convergence != 0) {
        warning("'calcPrices' nonlinear solver may not have successfully converged. 'BBsolve' reports: '", minResult$message, "'")
      }
    } else {
      priceEst_solution <- minResult$x
      if (minResult$termcd > 1) {
        warning("'calcPrices' may not have fully converged. 'nleqslv' termcd: ", minResult$termcd)
      }
    }


    if (isMax) .eq_warn_max(object, priceEst_solution, preMerger, subset)


    priceEst[subset] <- priceEst_solution
    names(priceEst) <- object@labels

    return(priceEst)
  }
)

#' @rdname Prices-Methods
#' @export
setMethod(
  f = "calcPrices",
  signature = "LogitBLP",
  definition = function(object, preMerger = TRUE, isMax = FALSE, ...) {
    # 1 Set prices and ownership
    output <- object@output
    priceStart <- object@priceStart
    nprods <- length(object@shares)

    if (preMerger) {
      subset <- rep(TRUE, nprods)
      owner <- object@ownerPre
      mc <- object@mcPre
    } else {
      subset <- object@subset
      owner <- object@ownerPost
      mc <- object@mcPost
    }


    priceStart <- priceStart[subset]

    ## Every LogitBLP class except MonComBLP (which has its own conduct), so
    ## subclasses solve the same level FOCs as their parent.
    if (!output && !methods::is(object, "MonComBLP")) {
      ## Input-market level FOCs remain defined when a candidate rate crosses
      ## zero. Cournot chooses quantities, so its FOC uses inverse demand;
      ## Bertrand chooses rates and uses the direct demand Jacobian.
      active_owner <- .retention_owner_bertrand(
        owner[subset, subset, drop = FALSE], getRetention(object, preMerger)[subset])
      active_mc <- mc[subset]
      cournot_input <- methods::is(object, "CournotBLP")
      model_at <- function(active_prices) {
        changed <- object
        candidate <- rep(NA_real_, nprods)
        candidate[subset] <- active_prices
        if (preMerger) changed@pricePre <- candidate
        else changed@pricePost <- candidate
        changed
      }
      share_at <- function(active_prices) {
        as.numeric(calcShares(model_at(active_prices), preMerger,
                              revenue = FALSE)[subset])
      }
      level_foc <- function(active_prices) {
        if (cournot_input) {
          changed <- model_at(active_prices)
          shares <- as.numeric(calcShares(changed, preMerger,
                                          revenue = FALSE)[subset])
          derivative <- elast(changed, preMerger, partial = TRUE)[
            subset, subset, drop = FALSE]
          condition <- if (any(!is.finite(derivative))) {
            NA_real_
          } else {
            rcond(derivative)
          }
          if (!is.finite(condition) || condition < 1e-12) {
            stop("input Cournot BLP requires a locally invertible demand Jacobian")
          }
          inverse <- solve(derivative)
          return((active_mc - active_prices) -
                   as.vector((active_owner * t(inverse)) %*% shares))
        }
        changed <- model_at(active_prices)
        shares <- as.numeric(calcShares(changed, preMerger, revenue = FALSE)[subset])
        derivative <- elast(changed, preMerger, partial = TRUE)[
          subset, subset, drop = FALSE]
        # Normalize by own share so tiny-market tail candidates cannot
        # satisfy an absolute residual while violating the pricing condition.
        (shares * diag(active_owner) - as.vector((t(derivative) * active_owner) %*%
                             (active_mc - active_prices))) /
          pmax(shares, .Machine$double.xmin)
      }
      maxit <- as.integer(object@control.equ$maxit)
      if (!length(maxit) || is.na(maxit) || maxit < 1L) maxit <- 150L
      roots <- list(priceStart, active_mc - 1)
      for (start in roots) {
        solved <- tryCatch(nleqslv::nleqslv(start, level_foc,
          method = "Broyden", control = list(maxit = maxit,
          ftol = object@control.equ$tol)), error = function(e) NULL)
        if (is.null(solved) || solved$termcd > 2L ||
            any(!is.finite(solved$x))) next
        residual <- tryCatch(max(abs(level_foc(solved$x))),
                             error = function(e) Inf)
        if (!is.finite(residual) || residual > 1e-6 ||
            any(share_at(solved$x) <= 0)) next
        result <- rep(NA_real_, nprods)
        result[subset] <- solved$x
        if (isMax) .eq_warn_max(object, solved$x, preMerger, subset)
        names(result) <- object@labels
        return(result)
      }
      stop("'calcPrices' could not find an admissible input BLP equilibrium with a small conduct-specific level-FOC residual.")
    }

    # 2 Define FOCs function (Unified for Root-Finding and Fixed-Point)
    FOC <- function(priceCand, as_fp = FALSE) {
      thisobj <- object
      thisPrice <- rep(0, nprods)
      thisPrice[subset] <- priceCand

      if (preMerger) {
        thisobj@pricePre <- thisPrice
      } else {
        thisobj@pricePost <- thisPrice
      }

      # Predicted Margins (Omega^-1 * S)
      predMargin <- calcMargins(thisobj, preMerger, level = TRUE)[subset]

      if (as_fp) {
        # Fixed Point Update: P = mc +/- Omega^-1 * S
        if (output) {
          return(mc[subset] + predMargin)
        } else {
          return(mc[subset] - predMargin)
        }
      } else {
        # Residual: (Actual Margin) - (Predicted Margin)
        margins <- if (output) priceCand - mc[subset] else mc[subset] - priceCand[subset]
        return(margins - predMargin)
      }
    }


    # 4 Solve FOCs

    # Strategy 1: SQUAREM (Contraction Mapping)
    sq_control <- list(tol = object@control.equ$tol, maxiter = 1500)
    if (!is.null(object@control.equ$maxit) && !is.na(object@control.equ$maxit)) {
      sq_control$maxiter <- object@control.equ$maxit
    }

    minResult <- tryCatch(
      {
        SQUAREM::squarem(par = priceStart, fixptfn = FOC, as_fp = TRUE, control = sq_control)
      },
      error = function(e) NULL
    )

    success <- FALSE
    if (!is.null(minResult) && minResult$convergence) {
      priceEst_solution <- minResult$par
      success <- TRUE
    }


    # Strategy 2: BBsolve (Fallback)
    if (!success) {
      # Fallback to original FOC (margin based) with BBsolve
      minResult <- BB::BBsolve(
        par = priceStart, fn = FOC,
        control = list(tol = object@control.equ$tol, maxit = 1500),
        quiet = TRUE
      )
      if (minResult$convergence == 0) {
        priceEst_solution <- minResult$par
        success <- TRUE
      }
    }

    # Strategy 3: nleqslv (Newton with Analytic Jacobian)
    if (!success) {
      nleqslv_maxit <- as.integer(object@control.equ$maxit)
      if (nprods <= 30 && (length(nleqslv_maxit) == 0 || is.na(nleqslv_maxit[1]) || nleqslv_maxit[1] < 1)) {
        nleqslv_maxit <- 150L
      }

      minResult <- nleqslv::nleqslv(
        x = priceStart, fn = FOC,
        method = "Newton",
        control = list(ftol = object@control.equ$tol, maxit = nleqslv_maxit)
      )

      priceEst_solution <- minResult$x
      if (minResult$termcd == 1) success <- TRUE
    }

    if (!success) {
      warning("'calcPrices' solver hierarchy (SQUAREM -> BBsolve -> nleqslv) may not have fully converged.")
    }

    # 5 Optional Hessian check for maximization
    if (isMax) .eq_warn_max(object, priceEst_solution, preMerger, subset)

    # 6 Return final prices
    result <- rep(NA, nprods)
    result[subset] <- priceEst_solution


    names(result) <- object@labels
    return(result)
  }
)
