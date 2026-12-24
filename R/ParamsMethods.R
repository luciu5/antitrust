#' @title Methods for Calculating Demand Parameters
#' @name Params-Methods
#' @docType methods

#' @aliases calcSlopes calcSlopes,ANY-method calcSlopes,AIDS-method calcSlopes,CES-method calcSlopes,CESNests-method calcSlopes,Linear-method calcSlopes,LogLin-method calcSlopes,Logit-method calcSlopes,LogitALM-method calcSlopes,CESALM-method calcSlopes,LogitCap-method calcSlopes,LogitCapALM-method calcSlopes,LogitNests-method calcSlopes,LogitNestsALM-method calcSlopes,PCAIDS-method calcSlopes,PCAIDSNests-method calcSlopes,Auction2ndLogit-method calcSlopes,Auction2ndLogitNests-method calcSlopes,Auction2ndLogitALM-method calcSlopes,Cournot-method calcSlopes,Stackelberg-method calcSlopes,LogitBLP-method calcSlopes,BargainingLogit-method calcSlopes,Bargaining2ndLogit-method getParms getParms,ANY-method getParms,Bertrand-method getNestsParms getNestsParms,PCAIDSNests-method getNestsParms,LogitNests-method getNestsParms,Auction2ndLogitNests-method getNestsParms,CESNests-method
#'
#' @description Recover the demand parameters consistent with the supplied
#'   observations and the model's assumptions about competition.
#'   \code{calcSlopes} uses the conditions of the selected game, so the same
#'   observed margins can imply different price sensitivity under Bertrand
#'   pricing and Cournot quantity choice. To inspect an existing model's
#'   parameter estimates, use \code{getParms}, or \code{getNestsParms} for
#'   its nesting parameters.
#' @param object An instance of the respective class (see description for the classes)
#' @param digits Number of decimal places used by \code{getParms} when rounding parameters and marginal costs (default 10).
#'
#' @return \code{calcSlopes()} returns a model object of the supplied class
#'   with its calibrated parameters. \code{getParms()} returns a named
#'   list of rounded demand parameters and baseline marginal costs
#'   (\code{mc}, in price units). \code{getNestsParms()} returns a
#'   one-column matrix of \code{sigma} values indexed by nest for nested
#'   Logit and CES, or a symmetric nest-by-nest weight matrix for nested
#'   PCAIDS.
#' @include MarginsMethods.R
#' @keywords methods
NULL

setGeneric(
  name = "calcSlopes",
  def = function(object, ...) {
    standardGeneric("calcSlopes")
  }
)
setGeneric(
  name = "getParms",
  def = function(object, ...) {
    standardGeneric("getParms")
  }
)
setGeneric(
  name = "getNestsParms",
  def = function(object, ...) {
    standardGeneric("getNestsParms")
  }
)


## Create a method to recover marginal cost using
## demand parameters and supplied prices
#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Cournot",
  definition = function(object) {
    .calibrate_plants(object)
  }
)

# Keep coefficients at full precision, including after a change in units.
.plant_costs <- function(k, linear) {
  force(k)
  if (linear) {
    list(mc = function(q) sum(q, na.rm = TRUE) / k,
         vc = function(q) sum(q, na.rm = TRUE)^2 / (2 * k),
         dmc = function(q) 1 / k)
  } else {
    list(mc = function(q) k, vc = function(q) sum(q, na.rm = TRUE) * k,
         dmc = function(q) 0)
  }
}

.calibrate_plants <- function(object) {
    prices <- object@prices
    quantities <- object@quantities
    quantities[is.na(quantities)] <- 0
    margins <- object@margins
    mktElast <- object@mktElast
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    cap <- object@capacitiesPre

    if (output) {
      mc <- t(t(1 - margins) * prices)
    } else {
      mc <- t(t(1 + margins) * prices)
    }

    products <- object@productsPre
    demand <- object@demand
    owner <- object@ownerPre
    mcfunPre <- object@mcfunPre
    nprods <- ncol(quantities)
    nplants <- nrow(quantities)

    noCosts <- length(mcfunPre) == 0
    isLinearD <- demand == "linear"
    isLinearC <- object@cost == "linear"

    quantTot <- colSums(quantities, na.rm = TRUE)
    quantPlants <- rowSums(quantities, na.rm = TRUE)
    quantOwner <- crossprod(owner, quantities)
    stack <- methods::is(object, "Stackelberg")
    leader <- if (stack) object@isLeaderPre & products else NULL
    leadership <- stack && any(leader)

    isConstrained <- quantPlants >= cap

    if (!noCosts) {
      mcPre <- sapply(1:nplants, function(i) {
        object@mcfunPre[[i]](quantities[i, ])
      })
    }

    if (stack && !noCosts) {
      if (length(object@dmcfunPre) != nplants)
        stop("Supply one marginal cost derivative per Stackelberg plant.")
      dmcPre <- vapply(seq_len(nplants), function(i)
        object@dmcfunPre[[i]](quantities[i, ]), numeric(1))
    }
    sharesOwner <- t(t(quantOwner) / quantTot)

    minDemand <- function(theta) {
      if (noCosts) {
        thiscap <- theta[1:nplants]
        theta <- theta[-(1:nplants)]
        mcPre <- ifelse(isLinearC, quantPlants / thiscap, thiscap)
        dmcPre <- ifelse(isLinearC, 1 / thiscap, 0)
      }

      thisints <- theta[1:nprods]
      thisslopes <- theta[-(1:nprods)]

      thisprices <- ifelse(isLinearD, thisints + thisslopes * quantTot,
        exp(thisints) * quantTot^thisslopes
      )

      thisPartial <- ifelse(isLinearD,
        thisslopes,
        exp(thisints) * thisslopes * quantTot^(thisslopes - 1)
      )


      d2p <- ifelse(isLinearD, 0, (thisslopes - 1) * thisPartial / quantTot)
      mr <- .plant_mr(quantities, thisprices, thisPartial, d2p, owner,
                      leader, products, isConstrained, dmcPre)
      interior <- products & !isConstrained
      if (leadership) {
        # Retain the leader model's level-moment objective.
        dist <- c((mr - mcPre)[interior], thisprices - prices)
        if (noCosts) dist <- c(dist, (mcPre - mc)[products])
      } else {
        dist <- c((mr / mcPre - 1)[interior], thisprices / prices - 1,
                  (1 / mktElast) / (thisPartial * quantTot / prices) - 1)
        if (noCosts) dist <- c(dist, (mcPre / mc - 1)[products])
      }
      return(sum((dist * 10)^2, na.rm = TRUE))
    }


    implied <- margins / sharesOwner
    implied[!products | !is.finite(implied)] <- NA_real_
    elasticity <- outSign * colMeans(implied, na.rm = TRUE)
    missing <- !is.finite(elasticity) | elasticity == 0
    elasticity[missing] <- 1 / mktElast[missing]
    bStart <- ifelse(isLinearD, elasticity * prices / quantTot, elasticity)
    intStart <- ifelse(isLinearD, prices - bStart * quantTot,
                       log(prices) - bStart * log(quantTot))
    parmStart <- c(intStart, bStart)

    lowerB <- c(ifelse(isLinearD & output, 0, -Inf), rep(if (output) -Inf else 0, nprods))
    upperB <- c(ifelse(isLinearD & !output, 0, Inf), rep(if (output) 0 else Inf, nprods))

    if (noCosts) {
      mcStart <- rowMeans(mc, na.rm = TRUE)
      guess <- sweep(1 + sweep(sharesOwner, 2, elasticity, "*"), 2, prices, "*")
      guess[!products] <- NA_real_
      absent <- !is.finite(mcStart)
      mcStart[absent] <- rowMeans(guess, na.rm = TRUE)[absent]
      if (any(!is.finite(mcStart) | mcStart <= 0))
        stop("Cannot initialize positive plant costs. Check margins and elasticities.")
      capStart <- ifelse(isLinearC, quantPlants / mcStart, mcStart)
      parmStart <- c(capStart, parmStart)

      lowerB <- c(rep(0, nplants), lowerB)
      upperB <- c(rep(Inf, nplants), upperB)
    }


    ## The calibration objective divides by costs and inverse-demand slopes.
    ## Zero bounds therefore let a finite-difference step evaluate Inf. Keep
    ## those bounds inside the feasible domain, relative to the start's units,
    ## and scale the optimizer so changing quantity units does not destabilize
    ## otherwise identical markets. The calibration residuals are unchanged.
    if (noCosts) {
      lowerB[seq_len(nplants)] <- sqrt(.Machine$double.eps) * abs(capStart)
    }
    slope_index <- length(parmStart) - nprods + seq_len(nprods)
    slope_floor <- sqrt(.Machine$double.eps) * abs(bStart)
    if (output) {
      upperB[slope_index] <- -slope_floor
    } else {
      lowerB[slope_index] <- slope_floor
    }
    control <- list(parscale = ifelse(parmStart == 0, 1, abs(parmStart)),
                    ndeps = rep(1e-6, length(parmStart)), maxit = 1000, factr = 1e3)
    controls <- object@control.slopes
    controls$reltol <- NULL
    control[names(controls)] <- controls
    fit <- optim(parmStart, minDemand, method = "L-BFGS-B",
                 lower = lowerB, upper = upperB, control = control)
    if (fit$convergence != 0 && fit$value > 1e-8)
      warning("Plant calibration did not converge: ", fit$message)
    bestParms <- fit$par
    if (noCosts) {
      functions <- lapply(seq_len(nplants), function(i)
        .plant_costs(bestParms[i], isLinearC[i]))
      names(functions) <- object@labels[[1]]
      object@mcfunPre <- lapply(functions, "[[", "mc")
      object@vcfunPre <- lapply(functions, "[[", "vc")
      if (stack) object@dmcfunPre <- lapply(functions, "[[", "dmc")
      bestParms <- bestParms[-seq_len(nplants)]
    }
    if (length(object@mcfunPost) == 0) {
      object@mcfunPost <- object@mcfunPre
      object@vcfunPost <- object@vcfunPre
      if (stack) object@dmcfunPost <- object@dmcfunPre
    }
    intercepts <- bestParms[1:nprods]
    slopes <- bestParms[-(1:nprods)]


    object@intercepts <- intercepts
    object@slopes <- slopes


    object
}

.product_weights <- function(object) {
  sqrt(pmax(object@weights, 0))
}

.weighted_avg_price <- function(object, prices, shares) {
  weighted.mean(prices, shares * object@weights)
}


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Stackelberg",
  definition = function(object) {
    .calibrate_plants(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Linear",
  definition = function(object) {
    margins <- object@margins
    quantities <- object@quantities
    prices <- object@prices
    diversion <- object@diversion
    ownerPre <- object@ownerPre
    symmetry <- object@symmetry

    nprod <- length(margins)


    if (!symmetry) {
      slopes <- matrix(margins * prices, ncol = nprod, nrow = nprod, byrow = TRUE)
      slopes <- diag(ownerPre) / rowSums(slopes * diversion * ownerPre) * quantities
      slopes <- -t(slopes * diversion)
    } else {
      existMargins <- which(!is.na(margins))

      revenues <- prices * quantities
      k <- existMargins[1] ## choose a diagonal demand parameter corresponding to a provided margin


      minD <- function(betas) {
        # enforce symmetry

        B <- diag(betas[1:nprod])
        B[upper.tri(B, diag = FALSE)] <- betas[-(1:nprod)]
        B <- t(B)
        B[upper.tri(B, diag = FALSE)] <- betas[-(1:nprod)]

        elast <- t(B * tcrossprod(1 / quantities, prices))

        marginsCand <- -1 * as.vector(solve(elast * ownerPre) %*% (revenues * diag(ownerPre))) / revenues

        m1 <- 1 - marginsCand / margins
        m2 <- as.vector(diversion + t(B) / diag(B)) # measure distance between observed and predicted diversion


        measure <- c(m1, m2)

        return(sum(measure^2, na.rm = TRUE))
      }


      ## Create starting values for optimizer

      bKnown <- -quantities[k] / (prices[k] * margins[k])
      bStart <- bKnown * diversion[k, ] / diversion[, k]

      ## `constrOptim()` requires a strictly interior starting point.  For a
      ## complete diversion matrix the old component-wise repair loop could
      ## never reach the interior (and could run forever): its updates moved
      ## the already-violating components in the wrong direction.  Construct a
      ## positive diagonal magnitude from a damped Perron system instead.  The
      ## small diagonal slack below is only used for the numerical inequality;
      ## the economic objective continues to use the supplied diversion data.
      diversion.off <- diversion
      diag(diversion.off) <- 0
      damping <- 1e-6
      bMagnitude <- try(
        solve(diag(nprod) - (1 - damping) * t(diversion.off), rep(1, nprod)),
        silent = TRUE
      )
      if (inherits(bMagnitude, "try-error") ||
        any(!is.finite(bMagnitude)) || any(bMagnitude <= 0)) {
        eig <- try(eigen(t(diversion.off), only.values = FALSE), silent = TRUE)
        if (!inherits(eig, "try-error")) {
          bMagnitude <- Re(eig$vectors[, which.max(Re(eig$values))])
          bMagnitude <- abs(bMagnitude)
        }
      }
      if (inherits(bMagnitude, "try-error") ||
        any(!is.finite(bMagnitude)) || any(bMagnitude <= 0)) {
        stop("'calcSlopes' cannot find a strictly feasible symmetric-demand starting point from the supplied diversions. Consider setting 'symmetry' equal to FALSE.")
      }

      bDiagStart <- -abs(bKnown) * bMagnitude / bMagnitude[k]
      constraint.diversion <- diversion
      diag(constraint.diversion) <- diag(constraint.diversion) - 1e-5
      if (any(!is.finite(t(constraint.diversion) %*% bDiagStart) |
        t(constraint.diversion) %*% bDiagStart <= 0)) {
        stop("'calcSlopes' cannot find a strictly feasible symmetric-demand starting point from the supplied diversions. Consider setting 'symmetry' equal to FALSE.")
      }

      bStart <- -sweep(diversion, 2, bDiagStart, "*")
      diag(bStart) <- bDiagStart
      parmStart <- c(diag(bStart), bStart[upper.tri(bStart, diag = FALSE)])


      ## constrain diagonal elements so that D'b >=0
      ## constrain off-diagonal elements to be non-negative.

      ui <- diag(length(parmStart))
      ui[1:nprod, 1:nprod] <- t(constraint.diversion)

      ci <- rep(0, length(parmStart))


      bestParms <- constrOptim(parmStart, minD,
        grad = NULL, ui = ui, ci = ci,
        control = object@control.slopes
      )

      slopes <- diag(bestParms$par[1:nprod])

      slopes[upper.tri(slopes, diag = FALSE)] <- bestParms$par[-(1:nprod)]
      slopes <- t(slopes)
      slopes[upper.tri(slopes, diag = FALSE)] <- bestParms$par[-(1:nprod)]
    }


    dimnames(slopes) <- list(object@labels, object@labels)


    intercept <- as.vector(quantities - slopes %*% prices)
    names(intercept) <- object@labels

    if (!symmetry &&
      !isTRUE(all.equal(slopes, t(slopes)))) {
      warning("Matrix of demand slopes coefficients is not symmetric. Demand parameters may not be consistent with utility maximization theory.")
    }

    if (any(intercept < 0)) {
      warning("Some demand intercepts are negative")
    }
    if (any(diag(slopes) > 0)) {
      warning("Some own-slope coefficients are positive")
    }

    object@slopes <- slopes
    object@intercepts <- intercept

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Logit",
  definition = function(object) {
    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    shareInside <- object@shareInside
    outSign <- if (object@output) -1 else 1

    if (is.na(idx)) {
      idxShare <- 1 - shareInside
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    nprods <- length(shares)
    # Share inversion fixes both the shares and diversion ratios. The
    # portfolio FOCs therefore determine margins up to a common factor.
    retainedOwner <- .retention_owner_bertrand(ownerPre, getRetention(object, TRUE))
    # Divide each Logit FOC by its own share before solving. This avoids
    # an ill-conditioned diagonal scale for very small observed shares.
    modelShares <- shares / (sum(shares) + if (is.na(idx)) idxShare else 0)
    kernel <- diag(nprods) - matrix(modelShares, nprods, nprods, byrow = TRUE)
    marginFactor <- drop(solve(kernel * retainedOwner, diag(ownerPre)))

    # Predicted proportional margins are (marginFactor / price) * b,
    # where b = outSign / alpha. Solve weighted least squares through
    # the origin. Bounds or absolute tolerances on alpha depend on the
    # currency unit. Normalize the regressor before forming its squares.
    used <- !is.na(margins) & prod_weights > 0
    if (!any(used) || any(!is.finite(prices[used]) | prices[used] == 0)) {
      stop("Logit calibration requires observed margins with positive weights and finite, nonzero prices.")
    }
    x <- prod_weights[used] * marginFactor[used] / prices[used]
    y <- prod_weights[used] * margins[used]
    scale <- max(abs(x))
    x <- x / scale
    minAlpha <- outSign * scale * (sum(x * x) / sum(x * y))
    if (!is.finite(minAlpha) || minAlpha * outSign <= 0) {
      stop("Observed margins do not identify a finite Logit price coefficient with the required sign.")
    }
    names(minAlpha) <- "alpha"

    # Compute final meanval analytically to match shares exactly
    if (is.na(idx)) {
      meanval <- log(shares) - log(idxShare) - minAlpha * (prices - idxPrice)
    } else {
      meanval <- rep(0, nprods)
      meanval[-idx] <- log(shares[-idx]) - log(idxShare) - minAlpha * (prices[-idx] - idxPrice)
    }

    names(meanval) <- object@labels


    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    object@priceOutside <- idxPrice
    object@mktSize <- object@insideSize / sum(shares)


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitBLP",
  definition = function(object) {
    shares <- object@shares
    prices <- object@prices
    idx <- object@normIndex
    shareInside <- object@shareInside

    # Get parameters from object
    alphaMean <- if (!is.null(object@slopes$alpha)) object@slopes$alpha else object@slopes$alphaMean
    if (is.null(alphaMean)) {
      stop("LogitBLP calcSlopes: missing 'alpha' (or 'alphaMean') in slopes.")
    }

    # Random coefficient on price
    sigma <- object@slopes$sigma
    if (is.null(sigma)) sigma <- 0

    # Get demographic parameters
    nDraws <- object@nDraws
    piDemog <- object@slopes$piDemog
    if (is.null(piDemog)) piDemog <- numeric(0)
    nDemog <- object@slopes$nDemog
    if (is.null(nDemog)) nDemog <- length(piDemog)
    if (length(nDemog) != 1L || !is.finite(nDemog) || nDemog < 0 ||
        nDemog != as.integer(nDemog)) {
      stop("'nDemog' must be a non-negative integer.")
    }
    nDemog <- as.integer(nDemog)
    sigmaNest <- object@slopes$sigmaNest
    if (is.null(sigmaNest)) sigmaNest <- 1

    # Get product characteristics
    prodChar <- object@slopes$prodChar # k x L matrix
    beta <- object@slopes$beta # length L vector (mean effects - absorbed in delta)
    sigmaChar <- object@slopes$sigmaChar # length L vector (random coeff std devs)
    pi <- object@slopes$pi # nDemog x L matrix (demog interactions)

    hasChar <- !is.null(prodChar) && !is.null(beta)
    nChar <- if (hasChar) ncol(prodChar) else 0

    # Check if meanval is already provided
    deltaProvided <- "meanval" %in% names(object@slopes) && !is.null(object@slopes$meanval)

    ## Obtain consumer integration points and normalized weights from the
    ## shared abstraction.  Legacy parameter-supplied objects retain their
    ## historical fixed-draw Monte Carlo default; fitted refactor objects
    ## record and reuse their selected rule.
    integration <- .blp_object_integration(object, legacy_default = "monte-carlo")
    consDraws <- integration$draws
    drawWeights <- integration$weights
    nDraws <- length(consDraws)

    stored_demog <- object@slopes$demogDraws
    stored_char <- object@slopes$charDraws
    if (is.null(integration$integrationPoints) &&
        !is.matrix(integration$draws) &&
        !any(grepl("^demog", integration$factorOrder))) {
      if (nDemog > 0L && is.null(stored_demog)) {
        demog_mean <- object@slopes$demogMean
        if (is.null(demog_mean)) demog_mean <- rep(0, nDemog)
        demog_cov <- object@slopes$demogCov
        if (is.null(demog_cov)) demog_cov <- diag(nDemog)
        demog_chol <- tryCatch(chol(demog_cov), error = function(e)
          stop("demogCov must be positive definite: ", e$message))
        stored_demog <- sweep(matrix(rnorm(nDraws * nDemog),
                                     nrow = nDraws) %*% demog_chol,
                              2L, demog_mean, "+")
      }
    }
    ## Serialized master objects stored char_random but not its underlying
    ## normal draws. Recalibration historically resampled those factors.
    factor_order <- integration$factorOrder
    if (is.null(factor_order)) factor_order <- character(0)
    has_joint_char_factor <- any(startsWith(factor_order, "char"))
    if (hasChar && !is.null(sigmaChar) && is.null(stored_char) &&
        !has_joint_char_factor) {
      stored_char <- matrix(rnorm(nDraws * nChar),
                            nrow = nDraws, ncol = nChar)
    }

    materialized <- .blp_materialize_draws(
      integration = integration, alphaMean = alphaMean, sigma = sigma,
      nDemog = nDemog, piDemog = piDemog,
      demogMean = object@slopes$demogMean,
      demogCov = object@slopes$demogCov,
      prodChar = prodChar, sigmaChar = object@slopes$sigmaChar,
      pi = object@slopes$pi, output = object@output,
      storedDemogDraws = stored_demog,
      storedCharDraws = stored_char
    )
    consDraws <- materialized$consDraws
    drawWeights <- materialized$weights
    nDraws <- length(drawWeights)
    demogDraws <- materialized$demogDraws
    alphas <- materialized$alphas
    charDraws <- materialized$charDraws
    char_random <- materialized$char_random

    # .blp_materialize_draws() already clips any wrong-sign alphas to a
    # small epsilon of the correct sign before returning (see
    # BLPIntegration.R); alphas here are already the clipped values. This
    # diagnostic reports the pre-clip wrong-sign count/mass.
    output <- object@output
    wrongSigns <- materialized$wrongSignCount
    wrongSignMass <- materialized$wrongSignMass
    if (!is.null(wrongSignMass) && wrongSignMass > 0) {
      warning(
        wrongSigns, " out of ", length(alphas),
        " individual price coefficients had the wrong sign before clipping (weighted mass ",
        format(wrongSignMass, digits = 6), "). They were clipped to enforce correct sign (",
        ifelse(output, "negative", "positive"), ")."
      )
    }

    nprods <- length(shares)
    if (is.na(idx)) {
      idxPrice <- object@priceOutside
    } else {
      idxPrice <- prices[idx]
    }

    if (deltaProvided) {
      delta <- object@slopes$meanval
      message("Using provided meanval (delta) for LogitBLP - skipping contraction mapping")
    } else {
      # Pre-compute price differences
      ## Use the same price normalization that will be installed below for
      ## markets without an outside good.  For outside-good markets idx is NA
      ## and this is the observed outside price.
      price_diff <- prices - idxPrice

      # Define the fixed point function
      # delta implicitly contains ? * X (mean characteristic effects)
      # We only add random deviations
      fpFunction <- function(delta) {
        # Base utility: delta + individual price effects
        utilities <- matrix(delta, nrow = nDraws, ncol = nprods, byrow = TRUE)
        utilities <- utilities + outer(alphas, price_diff, "*")

        # Add ONLY random deviations from mean characteristics
        # (mean effects already in delta)
        if (hasChar) {
          utilities <- utilities + char_random
        }

        # Nested shares, computed exactly as calcShares() does
        shares_draw <- .blp_nested_draw_shares(utilities, sigmaNest, outside = is.na(idx))

        predShares <- as.vector(crossprod(drawWeights, shares_draw))

        # BLP contraction mapping
        return(delta + sigmaNest * (log(shares) - log(predShares)))
      }

      # Run contraction mapping
      tol <- ifelse(!is.null(object@slopes$contractionTol),
        object@slopes$contractionTol, 1e-10
      )
      maxIter <- ifelse(!is.null(object@slopes$contractionMaxIter),
        object@slopes$contractionMaxIter, 1200
      )

      ## "damped" (default): the damped fixed point below. "squarem": SQUAREM
      ## acceleration of the same map, falling back to the damped iteration if
      ## it does not converge.
      method <- if (!is.null(object@slopes$contractionMethod)) object@slopes$contractionMethod else "damped"
      method <- match.arg(method, c("damped", "squarem"))

      message(
        "Running BLP contraction (", method, ", tol=", sprintf("%.0e", tol),
        ", maxIter=", maxIter, ")..."
      )

      dampFactor <- 0.5
      delta <- log(shares) + log(object@insideSize)

      accelerated <- if (identical(method, "squarem")) {
        tryCatch(SQUAREM::squarem(delta, fixptfn = fpFunction,
                                  control = list(tol = tol, maxiter = maxIter)),
                 error = function(e) NULL)
      }
      if (!is.null(accelerated) && isTRUE(accelerated$convergence) && all(is.finite(accelerated$par))) {
        delta <- accelerated$par
        message("BLP contraction converged in ", accelerated$fpevals, " map evaluations (SQUAREM)")
      } else for (iter in 1:maxIter) {
        deltaNew <- fpFunction(delta)
        absDiff <- max(abs(deltaNew - delta))
        relDiff <- max(abs((deltaNew - delta) / (abs(delta) + 1e-8)))

        if (relDiff < tol || absDiff < tol * 1e-2) {
          delta <- deltaNew
          message("BLP contraction converged in ", iter, " iterations")
          break
        }
        delta <- delta + dampFactor * (deltaNew - delta)
      }
      if (exists("iter", inherits = FALSE) && iter == maxIter) {
        warning("BLP contraction mapping did not converge within ", maxIter, " iterations")
      }

      ## Without an outside good, mean utilities are identified only up to a
      ## common additive constant.  Apply the existing normIndex convention
      ## after contraction so the fitted object agrees with calcShares() and
      ## with supplied-parameter BLP objects.
      if (!is.na(idx)) {
        delta <- delta - delta[idx]
      }
    }

    # Store results
    names(delta) <- object@labels
    names(alphaMean) <- "alphaMean"
    if (!is.null(sigma)) names(sigma) <- "sigma"
    if (!is.null(sigmaNest)) names(sigmaNest) <- "sigmaNest"
    if (length(piDemog) > 0) {
      names(piDemog) <- paste0("pi_", 1:length(piDemog))
    }

    # Create comprehensive slopes list with all parameters
    slopes_list <- list(
      alpha = as.numeric(alphaMean),
      alphaMean = alphaMean,
      meanval = delta,
      sigma = sigma,
      sigmaNest = sigmaNest,
      piDemog = piDemog,
      nDemog = nDemog,
      demogMean = if (nDemog > 0L) {
        if (is.null(object@slopes$demogMean)) rep(0, nDemog) else
          object@slopes$demogMean
      } else numeric(0),
      demogCov = if (nDemog > 0L) {
        if (is.null(object@slopes$demogCov)) diag(nDemog) else
          object@slopes$demogCov
      } else matrix(numeric(0), 0L, 0L),
      alphas = as.numeric(alphas),
      consDraws = consDraws,
      demogDraws = demogDraws,
      drawWeights = drawWeights,
      integrationWeights = drawWeights,
      integrationWeightsNormalized = TRUE,
      integration = integration$rule,
      integrationPoints = integration$integrationPoints,
      factorOrder = integration$factorOrder,
      nodesPerAxis = integration$nodesPerAxis,
      nNodes = if (identical(integration$rule, "gauss-hermite")) {
        integration$nodesPerAxis
      } else NULL
    )
    ## Contraction settings persist (only when set), so recalibrating uses the same rule.
    for (setting in c("contractionTol", "contractionMaxIter", "contractionMethod")) {
      slopes_list[[setting]] <- object@slopes[[setting]]
    }

    # Add characteristic parameters if they exist
    # Only save char_random when we have characteristics to avoid dimension errors
    if (hasChar) {
      slopes_list$prodChar <- prodChar
      slopes_list$beta <- beta
      if (!is.null(sigmaChar)) slopes_list$sigmaChar <- sigmaChar
      if (!is.null(charDraws)) slopes_list$charDraws <- charDraws
      if (!is.null(pi)) slopes_list$pi <- pi
      slopes_list$char_random <- char_random # Only save when hasChar = TRUE
    }

    object@slopes <- slopes_list
    object@nDraws <- as.numeric(nDraws)
    object@priceOutside <- idxPrice
    object@pricePre <- object@prices
    object@mktSize <- object@insideSize / sum(calcShares(object, preMerger = TRUE))

    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitCournot",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins

    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    mktElast <- object@mktElast
    shareInside <- object@shareInside
    diversion <- object@diversion
    output <- object@output
    outSign <- ifelse(output, -1, 1)
    margins <- margins * prices

    if (is.na(idx)) {
      idxShare <- 1 - shareInside
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    ## Choose starting parameter values
    notMissing <- which(!is.na(margins))[1]

    parmStart <- outSign / (margins[notMissing]) * (1 + shares[notMissing] / idxShare)
    mvalStart <- log(shares) - log(idxShare) - parmStart * (prices - idxPrice)
    if (!is.na(idx)) mvalStart <- mvalStart[-idx]
    parmStart <- c(parmStart, mvalStart)

    ## Uncover price coefficient and mean valuation from margins and revenue shares


    nprods <- length(shares)

    avgPrice <- .weighted_avg_price(object, prices, shares)


    ## Minimize the distance between observed and predicted margins
    minD <- function(theta) {
      alpha <- theta[1]

      if (!is.na(idx)) {
        meanval <- rep(0, nprods)
        meanval[-idx] <- theta[-1]
      } else {
        meanval <- theta[-1]
      }

      predshares <- exp(meanval + alpha * (prices - idxPrice))
      # Extreme line-search proposals can underflow a product's share
      # or make the implied outside share round to zero. Reject those
      # proposals rather than feeding non-finite values to L-BFGS-B.
      if (!is.finite(sum(predshares)) || any(predshares <= 0)) return(log(.Machine$double.xmax))
      predshares <- predshares / (is.na(idx) + sum(predshares))
      probs <- predshares

      if (!is.na(mktElast)) {
        shareInside <- 1 - mktElast / (alpha * avgPrice)
        probs <- probs / sum(probs, na.rm = TRUE) * shareInside
      }

      preddiversion <- tcrossprod(1 / (1 - probs), probs)
      diag(preddiversion) <- -1

      predsharesFirm <- as.numeric(ownerPre %*% probs)

      if (is.na(idx)) {
        idxPredShare <- 1 - sum(probs)
      } else {
        idxPredShare <- probs[idx]
      }
      if (any(probs <= 0 | probs >= 1) || idxPredShare <= 0) return(log(.Machine$double.xmax))
      marginsCand <- (1 + predsharesFirm / idxPredShare) / alpha

      marginsCand <- outSign * (marginsCand)

      m1 <- prod_weights * (margins - marginsCand)
      m2 <- prod_weights * log(probs / shares)
      m3 <- drop(log(diversion / preddiversion))
      measure <- sum((c(m1, m2, m3))^2, na.rm = TRUE)

      # A monotone transform preserves the least-squares minimizer and
      # lets the line search backtrack even from very large trial losses.
      return(log1p(min(measure, .Machine$double.xmax)))
    }


    ##  Constrained optimizer to look for solutions where alpha<0,
    lowerB <- upperB <- c(1e6, rep(12, length(parmStart) - 1))
    lowerB <- lowerB * -1

    if (output) {
      upperB[1] <- -1e-5
    } else {
      lowerB[1] <- 1e-5
    }

    minTheta <- optim(parmStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )


    # A flat penalty can satisfy the optimizer's convergence criterion.
    if (!is.finite(minTheta$value) || minTheta$value >= log(.Machine$double.xmax)) {
      stop("Logit Cournot calibration failed to find valid probabilities and finite moments.")
    }
    if (minTheta$convergence != 0) {
      warning("'calcSlopes' nonlinear solver may not have successfully converge. Reason: '", minTheta$message, "'")
    }


    minAlpha <- minTheta$par[1]
    names(minAlpha) <- "alpha"

    if (is.na(idx)) {
      meanval <- minTheta$par[-1]
    } else {
      meanval <- rep(0, nprods)
      meanval[-idx] <- minTheta$par[-1]
    }

    names(meanval) <- object@labels


    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    object@priceOutside <- idxPrice
    object@mktSize <- object@insideSize / sum(shares)


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogLin",
  definition = function(object) {
    margins <- object@margins
    quantities <- object@quantities
    prices <- object@prices
    ownerPre <- object@ownerPre

    revenues <- prices * quantities

    nprods <- length(margins)

    diversion <- object@diversion * tcrossprod(quantities, 1 / quantities)

    slopes <- matrix(margins * revenues, ncol = nprods, nrow = nprods, byrow = TRUE)

    slopes <- (revenues * diag(ownerPre)) / rowSums(slopes * diversion * ownerPre)
    slopes <- -t(slopes * diversion)

    dimnames(slopes) <- list(object@labels, object@labels)

    intercept <- as.vector(log(quantities) - slopes %*% log(prices))
    names(intercept) <- object@labels

    object@slopes <- slopes
    object@intercepts <- intercept

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "AIDS",
  definition = function(object) {
    ## Uncover linear demand slopes
    shares <- object@shares
    prices <- object@prices
    margins <- object@margins
    diversion <- object@diversion
    labels <- object@labels
    ownerPre <- object@ownerPre
    parmStart <- object@parmStart
    mktElast <- ifelse(length(object@mktElast) == 0, NA, object@mktElast)
    nprod <- length(shares)

    cancalibrate <- apply(diversion, 1, function(x) {
      !any(x == 0)
    })
    idx <- which.max(ifelse(cancalibrate, shares, -1))


    if (any(is.na(parmStart))) {
      parmStart[2] <- -1.2
      parmStart[1] <- (1 - shares[idx] + parmStart[2] * (1 - shares[idx])) * shares[idx] - .1
      if (parmStart[1] >= 0) {
        parmStart[1] <- -.5
      }
    }
    minD <- function(s) {
      # enforce symmetry
      thismktElast <- s[2]
      betas <- s[1]

      betas <- -diversion[idx, ] / diversion[, idx] * betas

      B <- t(diversion * betas)
      # diag(B)=  betas - rowSums(B) #enforce homogeneity of degree zero

      elast <- t(B / shares) + shares * (thismktElast + 1) # Caution: returns TRANSPOSED elasticity matrix
      diag(elast) <- diag(elast) - 1

      marginsCand <- -1 * as.vector(solve(elast * ownerPre) %*% (shares * diag(ownerPre))) / shares

      m1 <- 1 - marginsCand / margins
      m2 <- diversion / t(diversion) - tcrossprod(1 / betas, betas)
      m2 <- m2[upper.tri(m2)]
      m2 <- m2[is.finite(m2) & m2 != 0]
      m3 <- thismktElast - mktElast
      # m2 <- as.vector(diversion +  t(B)/diag(B)) #measure distance between observed and predicted diversion


      measure <- c(m1, m2, m3)


      return(sum(measure^2, na.rm = TRUE))
    }


    ui <- -diag(2)
    ui[2, 1] <- -1 / shares[idx]
    ui[2, 2] <- 1 - shares[idx]
    ui <- rbind(ui, c(0, -1))
    ci <- rep(0, 3)
    ci[2] <- -(1 - shares[idx])

    bestParms <- constrOptim(parmStart,
      f = minD, ui = ui, ci = ci, grad = NULL,
      control = object@control.slopes
    )


    betas <- -diversion[idx, ] / diversion[, idx] * bestParms$par[1]

    B <- t(diversion * betas)

    dimnames(B) <- list(object@labels, object@labels)

    object@slopes <- B

    if (abs(bestParms$par[2]) > 5) {
      warning("'mktElast' estimate is large: ", bestParms$par[2])
    }
    if (isTRUE(all.equal(bestParms$par[2], object@parmStart[2]))) {
      warning("'mktElast' estimate is not identified")
    }
    object@mktElast <- bestParms$par[2]
    object@intercepts <- as.vector(shares - B %*% log(prices))
    names(object@intercepts) <- object@labels


    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "PCAIDS",
  definition = function(object) {
    ## Uncover linear demand slopes from shares, knownElast and mktElast
    ## Since demand is linear IN LOG PRICE, model assumes that slopes remain unchanged following merger

    shares <- object@shares
    diversion <- object@diversion
    labels <- object@labels

    nprod <- length(shares)

    idx <- object@knownElastIndex

    shareKnown <- shares[idx]


    minD <- function(bknown) {
      # enforce symmetry
      betas <- -diversion[idx, ] / diversion[, idx] * bknown


      B <- t(diversion * betas)


      m1 <- bknown - shareKnown * (object@knownElast + 1 - shareKnown * (object@mktElast + 1))

      m2 <- diversion / t(diversion) - tcrossprod(1 / diag(B), diag(B))
      m2 <- m2[upper.tri(m2)]
      m2 <- m2[is.finite(m2) & m2 != 0]

      measure <- c(m1, m2)

      return(sum(measure^2))
    }


    bestBeta <- optimize(minD,
      upper = 0, lower = -1e6
    )


    betas <- -diversion[idx, ] / diversion[, idx] * bestBeta$minimum


    B <- t(diversion * betas)


    dimnames(B) <- list(labels, labels)
    object@slopes <- B
    object@intercepts <- as.vector(shares - B %*% log(object@prices))
    names(object@intercepts) <- object@labels

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "PCAIDSNests",
  definition = function(object) {
    ## Uncover linear demand slopes from shares, knownElast, mktElast, margins, and nesting structure


    knownIndx <- object@knownElastIndex
    knownElast <- object@knownElast
    mktElast <- object@mktElast
    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    nests <- object@nests


    shareKnown <- shares[knownIndx]
    nprods <- length(shares)


    nNests <- nlevels(nests)
    nests <- as.numeric(nests)

    bKnown <- shareKnown * (knownElast + 1 - shareKnown * (mktElast + 1))


    calcB <- function(n) {
      nestWeights <- diag(nNests)
      nestWeights[upper.tri(nestWeights)] <- nestWeights[lower.tri(nestWeights)] <- n

      nestWeights <- nestWeights[nests, nests]

      sumWeights <- sum(shares * nestWeights[, knownIndx], na.rm = TRUE) - shareKnown

      beta <- shares / shareKnown
      beta <- beta * (rowSums(t(shares * t(nestWeights)), na.rm = TRUE) - shares)
      beta <- beta / sumWeights

      b <- beta * bKnown


      B <- -bKnown * (tcrossprod(shares) * nestWeights) / (shareKnown * sumWeights)


      diag(B) <- b

      return(B)
    }

    minD <- function(theseNests) {
      Bcand <- calcB(theseNests)

      elast <- t(Bcand / shares) + shares * (mktElast + 1)
      diag(elast) <- diag(elast) - 1

      marginsCand <- -1 * as.vector(solve(elast * ownerPre) %*% (shares * diag(ownerPre))) / shares

      measure <- sum((margins - marginsCand)^2, na.rm = TRUE)

      return(measure)
    }

    minNests <- optim(object@nestsParms, minD,
      method = "L-BFGS-B",
      lower = 0, upper = 1,
      control = object@control.slopes
    )$par

    B <- calcB(minNests)

    object@nestsParms <- minNests


    dimnames(B) <- list(object@labels, object@labels)
    object@slopes <- B
    object@intercepts <- as.vector(shares - B %*% log(object@prices))
    names(object@intercepts) <- object@labels


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitCap",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    capacities <- object@capacitiesPre / object@insideSize
    idx <- object@normIndex
    output <- object@output


    if (is.na(idx)) {
      idxShare <- 1 - object@shareInside
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    ## Uncover price coefficient and mean valuation from margins and revenue shares


    nprods <- length(shares)
    revenues <- shares * prices

    ## create a matrix of 1s and 0s where the i,jth element equals 1 if product i is NOT producing at capacity
    notBinds <- matrix(as.numeric(capacities > shares), ncol = nprods, nrow = nprods, byrow = TRUE)
    ## create a TRUE/FALSE vector equal to TRUE if a single product firm is capacity constrained
    singleConstrained <- rowSums(object@ownerPre > 0) == 1 & capacities == shares

    ## Minimize the distance between observed and predicted margins
    minD <- function(alpha) {
      ## the following returns the elasticity TRANSPOSED
      elast <- -alpha * matrix(prices * shares, ncol = nprods, nrow = nprods)
      diag(elast) <- alpha * prices + diag(elast)


      FOC <- revenues * diag(ownerPre) + (elast * ownerPre * notBinds) %*% (margins * revenues)

      ## omit the FOCs of single product, capacity constrained firms
      measure <- sum((prod_weights[!singleConstrained] * as.vector(FOC[!singleConstrained]))^2, na.rm = TRUE)

      return(measure)
    }


    if (output) {
      bounds <- c(-1e6, 0)
    } else {
      bounds <- c(0, 1e6)
    }

    minAlpha <- optimize(minD, bounds,
      tol = object@control.slopes$reltol
    )$minimum


    meanval <- log(shares) - log(idxShare) - minAlpha * (prices - idxPrice)

    names(meanval) <- object@labels

    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    object@mktSize <- object@insideSize / sum(shares)


    return(object)
  }
)


# At observed shares the buyer FOCs are linear in the inverse rate slope.
# Profile that slope and invert shares, leaving only the nest scales to fit.
.calibrate_nested_input <- function(object) {
  s <- object@shares
  p <- object@prices
  nests <- object@nests
  n <- length(s)
  groups <- levels(nests)
  free <- tabulate(nests, length(groups)) > 1
  conditional <- s / stats::ave(s, nests, FUN = sum)
  same <- outer(as.integer(nests), as.integer(nests), "==")
  owner <- .retention_owner_bertrand(object@ownerPre, getRetention(object, TRUE))
  w <- .product_weights(object)
  used <- !is.na(object@margins) & w > 0
  if (!any(used) || any(!is.finite(p[used]) | p[used] == 0)) {
    stop("Nested input calibration requires observed markdowns at finite, nonzero rates.")
  }
  profile <- function(scale, fitted = FALSE) {
    sigma <- stats::setNames(rep(1, length(groups)), groups)
    sigma[free] <- scale
    # Entry i,j is the derivative of share j with respect to rate i,
    # divided by the rate slope and share i.
    inv <- 1 / sigma[nests]
    kernel <- diag(as.numeric(inv), n) - matrix(s, n, n, byrow = TRUE) -
      (inv - 1) * same * matrix(conditional, n, n, byrow = TRUE)
    factor <- drop(solve(kernel * owner, diag(object@ownerPre)))
    x <- w[used] * factor[used] / p[used]
    y <- w[used] * object@margins[used]
    norm <- max(abs(x))
    x <- x / norm
    b <- sum(x * y) / sum(x^2)
    if (fitted) {
      if (!is.finite(b) || b <= 0) stop("Markdowns do not identify a positive rate coefficient.")
      return(list(alpha = c(alpha = norm / b), sigma = sigma))
    }
    diversion <- -kernel / diag(kernel)
    sum((max(0, b) * x - y)^2) + sum((diversion - object@diversion)^2, na.rm = TRUE)
  }
  start <- object@parmsStart[-1]
  if (any(free)) {
    if (!object@constraint && length(start) == length(groups)) start <- start[free]
    if (length(start) == 1L) {
      objective <- function(z) profile(z)
      opt <- optimize(objective, c(.001, 1), tol = 1e-9)
      candidates <- c(.001, opt$minimum, 1)
      scale <- candidates[which.min(sapply(candidates, objective))]
    } else {
      opt <- optim(start, profile, method = "L-BFGS-B", lower = .001, upper = 1,
                   control = object@control.slopes)
      if (opt$convergence != 0) warning("Nested input calibration: ", opt$message)
      scale <- opt$par
    }
  } else {
    scale <- numeric()
  }
  slopes <- profile(scale, fitted = TRUE)
  if (any(slopes$sigma[free] %in% c(.001, 1))) warning("nesting parameter 'sigma' at boundary constraint.")
  utility <- log(s / conditional) + slopes$sigma[nests] * log(conditional)
  idx <- object@normIndex
  outside <- if (is.na(idx)) log(1 - object@shareInside) else utility[idx]
  refPrice <- if (is.na(idx)) object@priceOutside else p[idx]
  slopes$meanval <- stats::setNames(utility - outside - slopes$alpha * (p - refPrice), object@labels)
  object@slopes <- slopes
  object@priceOutside <- refPrice
  object@mktSize <- object@insideSize / sum(s)
  object
}

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitNests",
  definition = function(object) {
    if (!object@output) return(.calibrate_nested_input(object))
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    nprods <- length(shares)
    prod_weights <- .product_weights(object)

    diversion <- object@diversion
    margins <- object@margins


    prices <- object@prices
    idx <- object@normIndex

    parmsStart <- object@parmsStart
    nests <- object@nests
    nestCnt <- tapply(prices, nests, length)
    constraint <- object@constraint
    output <- object@output

    isSingletonNest <- nestCnt == 1


    sharesNests <- tapply(shares, nests, sum)[nests]
    sharesNests <- shares / sharesNests

    if (any(isSingletonNest)) {
      warning("Some nests contain only one product; their nesting parameters are not identified.
              Normalizing these parameters to 1.")
    }


    ## create index variables, contingent on whether an outside good is defined
    isnotIdx <- rep(TRUE, nprods)

    if (is.na(idx)) {
      idxShare <- 1 - object@shareInside
      idxShareIn <- 1
      idxPrice <- object@priceOutside
      idxSigma <- 1
    } else {
      idxShare <- shares[idx]
      idxShareIn <- sharesNests[idx]
      idxPrice <- prices[idx]

      isnotIdx[idx] <- FALSE
    }


    if (!constraint && length(parmsStart) == length(isSingletonNest) + 1L) {
      parmsStart <- parmsStart[c(TRUE, !isSingletonNest)] # always retain first element; this is
      # the initial value for price coefficient
    }
    ## Uncover price coefficient and mean valuation from margins and revenue shares


    ## Choose starting parameter values according to flat logit
    notMissing <- which(!is.na(margins))[1]

    mvalStart <- log(shares) - log(idxShare) - parmsStart[1] * (prices - idxPrice)
    mvalStart <- mvalStart[isnotIdx]

    parmsStart <- c(parmsStart[1], mvalStart, parmsStart[-1])


    ## Minimize the distance between observed and predicted margins
    minD <- function(theta) {
      alpha <- theta[1]
      theta <- theta[-1]
      meanval <- rep(0, nprods)
      meanvalIdx <- 1:(nprods - !is.na(idx))
      meanval[isnotIdx] <- theta[meanvalIdx]
      theta <- theta[-meanvalIdx]
      sigma <- as.numeric(isSingletonNest)
      sigma[!isSingletonNest] <- theta


      outVal <- ifelse(is.na(idx), exp(alpha * object@priceOutside), 0)

      predSharesIn <- exp((meanval + alpha * prices) / sigma[nests])

      inclusiveValue <- log(tapply(predSharesIn, nests, sum, na.rm = TRUE))

      predSharesAcross <- exp(sigma * inclusiveValue)
      predSharesAcross <- predSharesAcross / (outVal + sum(predSharesAcross, na.rm = TRUE))


      predSharesIn <- predSharesIn / exp(inclusiveValue)[nests]

      predSharesAcross <- predSharesAcross[nests]
      predshares <- predSharesIn * predSharesAcross

      revenues <- prices * predshares

      ## The following returns the transpose of the elasticity matrix
      elasticity <- diag((1 / sigma - 1) * alpha)
      elasticity <- elasticity[nests, nests]
      # The within-nest effect uses P(product | nest), not P(nest).
      elasticity <- elasticity * matrix(predSharesIn * prices, ncol = nprods, nrow = nprods)
      elasticity <- -1 * (elasticity + alpha * matrix(predshares * prices, ncol = nprods, nrow = nprods))
      diag(elasticity) <- diag(elasticity) + (1 / sigma[nests]) * alpha * prices

      preddiversion <- -elasticity / diag(elasticity) * tcrossprod(1 / predshares, predshares)
      diag(preddiversion) <- -1

      elastInv <- try(solve(elasticity * ownerPre), silent = TRUE)
      if (any(class(elastInv) == "try-error")) {
        elastInv <- MASS::ginv(elasticity * ownerPre)
      }


      marginsCand <- -1 * as.vector(elastInv %*% (revenues * diag(ownerPre))) / revenues
      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m2 <- prod_weights * (predshares - shares)
      m3 <- drop(diversion - preddiversion)
      measure <- sum((c(m1, m2, m3) * 100)^2, na.rm = TRUE)


      return(measure)
    }

    ##  Constrained optimizer to look for solutions where alpha<0,  1 > sigma > 0.
    ##  sigma > 1 or sigma < 0 imply complements
    lowerB <- upperB <- rep(-Inf, length(parmsStart))
    upperB <- upperB * -1

    if (!output) {
      lowerB[1] <- 0
    } else {
      upperB[1] <- 0
    }

    upperB[-(1:((nprods - !is.na(idx)) + 1))] <- 1
    lowerB[-(1:((nprods - !is.na(idx)) + 1))] <- 1e-3

    minTheta <- optim(parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )


    if (minTheta$convergence != 0) {
      warning("'calcSlopes' nonlinear solver did not successfully converge. Reason: '", minTheta$message, "'")
    }


    minAlpha <- minTheta$par[1]
    names(minAlpha) <- "alpha"


    minSigma <- as.numeric(isSingletonNest)
    meanval <- rep(0, nprods)

    meanval[isnotIdx] <- minTheta$par[2:((nprods - !is.na(idx)) + 1)]
    minSigma[!isSingletonNest] <- minTheta$par[-(1:((nprods - !is.na(idx)) + 1))]


    minSigmaOut <- minSigma
    minSigma <- minSigma[nests]
    names(minSigmaOut) <- levels(nests)

    if (any(minSigmaOut %in% (c(1e-3, 1)))) warning("nesting parameter 'sigma' at boundary constraint.")


    names(meanval) <- object@labels

    object@slopes <- list(alpha = minAlpha, sigma = minSigmaOut, meanval = meanval)

    return(object)
  }
)


# With no observed price levels, conditional dollar markups still identify
# the inverse slope. Profile it out before estimating outside or nest shares.
# A normalized Jacobian checks whether these moments separate the parameters.
.auction_unpriced_fit <- function(object, shape, n, lower, upper, control) {
  m <- object@margins
  keep <- !is.na(m) & object@weights > 0
  fail <- function() stop("Conditional margins do not identify the auction parameters.")
  if (!any(keep) || any(!is.finite(m[keep]))) fail()
  unit <- max(abs(m[keep]))
  if (!is.finite(unit) || unit <= 0) fail()
  w <- .product_weights(object)[keep]
  observed <- w * m[keep] / unit
  moments <- function(x, scale = NULL) {
    terms <- shape(x)
    coefficient <- w * terms$markup[keep]
    if (is.null(scale)) scale <- sum(observed * coefficient) / sum(coefficient^2)
    if (!is.finite(scale) || scale <= 0 || any(!is.finite(coefficient))) fail()
    list(errors = c(scale * coefficient - observed, terms$diversion), scale = scale)
  }
  objective <- function(x) sum(moments(x)$errors^2)
  if (n == 1L) {
    fit <- optimize(objective, c(lower, upper), tol = 1e-10)
    choices <- c(lower, fit$minimum, upper)
    x <- choices[which.min(vapply(choices, objective, numeric(1)))]
  } else {
    fit <- stats::nlminb(rep(.5, n), objective, lower = lower, upper = upper,
      control = list(rel.tol = 1e-10, iter.max = if (is.null(control$maxit)) 300 else control$maxit))
    if (fit$convergence != 0L) stop("Auction calibration failed: ", fit$message)
    x <- fit$par
  }
  scale <- moments(x)$scale
  errors <- function(z) moments(z[-1], exp(z[1]))$errors
  z <- c(log(scale), x)
  base <- errors(z)
  if (length(base) < length(z)) fail()
  J <- vapply(seq_along(z), function(i) {
    h <- if (i > 1 && z[i] > upper - 1e-6) -1e-6 else 1e-6
    zz <- z
    zz[i] <- zz[i] + h
    (errors(zz) - base) / h
  }, numeric(length(base)))
  d <- svd(J, nu = 0, nv = 0)$d
  if (min(d) <= 1e-7 * max(d)) fail()
  c((if (object@output) -1 else 1) / (scale * unit), x)
}

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Auction2ndLogitNests",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    nprods <- length(shares)
    prod_weights <- .product_weights(object)

    diversion <- object@diversion
    margins <- object@margins
    output <- object@output

    prices <- object@prices

    idx <- object@normIndex

    parmsStart <- object@parmsStart
    nests <- object@nests
    nestCnt <- tapply(shares, nests, length)
    constraint <- object@constraint

    nestMat <- tcrossprod(model.matrix(~ -1 + nests))


    dupCnt <- rowSums(ownerPre * nestMat) # only include the values in a given nest once

    isSingletonNest <- nestCnt == 1


    sharesBetween <- sharesNests <- as.vector(tapply(shares, nests, sum)[nests])
    sharesNests <- shares / sharesNests

    ownerShares <- drop(ownerPre %*% shares)

    if (any(isSingletonNest)) {
      warning("Some nests contain only one product; their nesting parameters are not identified.
              Normalizing these parameters to 1.")
    }


    ## create index variables, contingent on whether an outside good is defined
    isnotIdx <- rep(TRUE, nprods)

    if (is.na(idx)) {
      idxShare <- 1 - object@shareInside
      idxShareIn <- 1
      idxPrice <- object@priceOutside
      idxSigma <- 1
    } else {
      idxShare <- shares[idx]
      idxShareIn <- sharesNests[idx]
      idxPrice <- prices[idx]

      isnotIdx[idx] <- FALSE
    }


    if (!constraint && length(parmsStart) == length(isSingletonNest) + 1L) {
      parmsStart <- parmsStart[c(TRUE, !isSingletonNest)] # always retain first element; this is
      # the initial value for price coefficient
    }


    ## Minimize the distance between observed and predicted margins,
    ## diversions, shares
    minD <- function(theta) {
      alpha <- theta[1]
      theta <- theta[-1]
      sigma <- as.numeric(isSingletonNest)
      sigma[!isSingletonNest] <- theta


      ownerValue <- 1 - (1 - ((ownerPre * nestMat) %*% sharesNests))^sigma[nests]
      ownerValue <- drop(1 - ownerPre %*% (ownerValue * sharesBetween / dupCnt))

      marginsCand <- log(ownerValue) / (alpha * ownerShares)

      ## The following returns the transpose of the elasticity matrix
      elasticity <- diag((1 / sigma - 1) * alpha)
      elasticity <- elasticity[nests, nests]
      elasticity <- elasticity * matrix(shares * prices, ncol = nprods, nrow = nprods)
      elasticity <- -1 * (elasticity + alpha * matrix(shares * prices, ncol = nprods, nrow = nprods))
      diag(elasticity) <- diag(elasticity) + (1 / sigma[nests]) * alpha * prices

      preddiversion <- -elasticity / diag(elasticity) * tcrossprod(1 / shares, shares)
      diag(preddiversion) <- -1


      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m3 <- drop(diversion - preddiversion)
      measure <- sum((c(m1, m3) * 100)^2, na.rm = TRUE)


      return(measure)
    }

    ##  Constrained optimizer to look for solutions where alpha<0,  1 > sigma > 0.
    ##  sigma > 1 or sigma < 0 imply complements


    if (output) {
      lowerB <- c(-Inf, 0)
      upperB <- c(0, 1)
    } else {
      lowerB <- c(0, 0)
      upperB <- c(Inf, 1)
    }

    if (all(is.na(prices))) {
      shape <- function(x) {
        sigma <- rep(1, length(nestCnt))
        sigma[!isSingletonNest] <- x
        within <- drop((ownerPre * nestMat) %*% sharesNests)
        loss <- 1 - (1 - pmin(1, within))^sigma[nests]
        lost <- drop(ownerPre %*% (loss * sharesBetween / dupCnt))
        # The common price and slope factors cancel in diversion ratios.
        inv <- 1 / sigma[nests]
        elasticity <- -(1 + (inv - 1) * nestMat / sharesBetween) * shares
        diag(elasticity) <- diag(elasticity) + inv
        predicted <- -elasticity / diag(elasticity) * tcrossprod(1 / shares, shares)
        diag(predicted) <- -1
        observed <- !is.na(diversion)
        list(markup = -log1p(-lost) / ownerShares,
             diversion = (diversion - predicted)[observed])
      }
      n <- if (constraint) 1L else sum(!isSingletonNest)
      minTheta <- list(par = .auction_unpriced_fit(object, shape, n, 1e-6, 1,
        object@control.slopes))
    } else {
      minTheta <- optim(parmsStart, minD,
        method = "L-BFGS-B",
        lower = lowerB, upper = upperB,
        control = object@control.slopes
      )


      if (minTheta$convergence != 0) {
        warning("'calcSlopes' nonlinear solver did not successfully converge. Reason: '", minTheta$message, "'")
      }
    }
    minAlpha <- minTheta$par[1]
    names(minAlpha) <- "alpha"

    meanval <- log(shares) - log(idxShare)

    minSigma <- as.numeric(isSingletonNest)

    minSigma[!isSingletonNest] <- minTheta$par[-1]


    names(minSigma) <- levels(nests)
    # Invert the within-nest probabilities before choosing a reference.
    meanval <- meanval - (1 - minSigma[nests]) * log(sharesNests)
    if (!is.na(idx)) meanval <- meanval - meanval[idx]

    names(meanval) <- object@labels

    object@slopes <- list(alpha = minAlpha, sigma = minSigma, meanval = meanval)

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitCapALM",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    insideSize <- object@insideSize
    capacities <- object@capacitiesPre / insideSize
    mktElast <- object@mktElast
    priceOutside <- object@priceOutside
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    avgPrice <- .weighted_avg_price(object, prices, shares)

    nprods <- length(object@shares)


    ## Uncover price coefficient and mean valuation from margins and revenue shares


    revenues <- shares * prices

    ## create a matrix of 1s and 0s where the i,jth element equals 1 if product i is NOT producing at capacity
    notBinds <- matrix(as.numeric(capacities > shares), ncol = nprods, nrow = nprods, byrow = TRUE)
    ## create a TRUE/FALSE vector equal to TRUE if a single product firm is capacity constrained
    singleConstrained <- rowSums(ownerPre > 0) == 1 & capacities == shares


    minD <- function(theta) {
      alpha <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)
      elast <- -alpha * matrix(prices * probs, ncol = nprods, nrow = nprods)
      diag(elast) <- alpha * prices + diag(elast)


      revenues <- probs * prices

      elastInv <- try(solve(elast * ownerPre * notBinds), silent = TRUE)
      if (any(class(elastInv) == "try-error")) {
        elastInv <- MASS::ginv(elast * ownerPre * notBinds)
      }

      marginsCand <- outSign * as.vector(elastInv %*% (revenues * diag(ownerPre))) / revenues

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m1 <- m1[!singleConstrained]
      m2 <- mktElast / (avgPrice * alpha) - sOut
      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      # elast      <-   elast[isMargin,isMargin]
      # revenues   <-   revenues[isMargin]
      # ownerPre   <-   ownerPre[isMargin,isMargin]
      # margins    <-   margins[isMargin]

      # marginsCand <- -1 * as.vector(MASS::ginv(elasticity * ownerPre) %*% (revenues * diag(ownerPre))) / revenues
      # measure <- sum((margins - marginsCand)^2,na.rm=TRUE)

      # measure <- revenues * diag(ownerPre) + as.vector((elast * ownerPre) %*% (margins * revenues))
      # measure <- sum(measure^2,na.rm=TRUE)

      return(measure)
    }

    ## Constrain optimizer to look for alpha <0 (output) or >0 (input), and 0 < sOut < 1
    if (output) {
      # Output market: alpha < 0
      lowerB <- c(-Inf, 0.001)
      upperB <- c(-1e-10, 0.99)
    } else {
      # Input market: alpha > 0
      lowerB <- c(1e-10, 0.001)
      upperB <- c(Inf, 0.99)
    }


    if (!is.na(mktElast)) {
      upperB[1] <- mktElast / avgPrice
    }

    minTheta <- optim(object@parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )$par

    if (isTRUE(all.equal(minTheta[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      shares[idx]
      priceOutside <- prices[idx]
      minTheta[2] <- 0
      object@normIndex <- idx

      meanval <- log(shares) - log(shares[idx]) - minTheta[1] * (prices - priceOutside)
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2]) - minTheta[1] * (prices - priceOutside)
    }

    if (isTRUE(all.equal(minTheta[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    names(meanval) <- object@labels


    object@slopes <- list(alpha = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@priceOutside <- priceOutside
    object@mktSize <- insideSize / object@shareInside

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitNestsALM",
  definition = function(object) {
    ## Uncover Demand Coefficents

    ownerPre <- object@ownerPre
    shares <- object@shares
    prod_weights <- .product_weights(object)

    margins <- object@margins
    prices <- object@prices

    nprods <- length(shares)

    parmsStart <- object@parmsStart
    nests <- object@nests
    nestCnt <- tapply(prices, nests, length)
    constraint <- object@constraint
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    isSingletonNest <- nestCnt == 1


    if (any(isSingletonNest)) {
      warning("Some nests contain only one product; their nesting parameters are not identified.
              Normalizing these parameters to 1.")
    }


    if (!constraint && length(parmsStart) == length(isSingletonNest) + 2L) {
      parmsStart <- parmsStart[c(TRUE, TRUE, !isSingletonNest)] # always retain first two elements; these are
      # the initial value for price coefficient, outside share
    }

    ## Uncover price coefficient and mean valuation from margins and revenue shares


    nprods <- length(shares)

    sharesNests <- tapply(shares, nests, sum)[nests]

    sharesNests <- shares / sharesNests


    minD <- function(theta) {
      alpha <- theta[1]
      sOut <- theta[2]
      sigma <- as.numeric(isSingletonNest)
      sigma[!isSingletonNest] <- theta[-c(1, 2)]

      probs <- shares * (1 - sOut)
      elast <- diag((1 / sigma - 1) * alpha)
      elast <- elast[nests, nests]
      elast <- elast * matrix(sharesNests * prices, ncol = nprods, nrow = nprods)
      elast <- -1 * (elast + alpha * matrix(probs * prices, ncol = nprods, nrow = nprods))
      diag(elast) <- diag(elast) + (1 / sigma[nests]) * alpha * prices


      revenues <- probs * prices
      marginsCand <- outSign * as.vector(solve(elast * ownerPre) %*% (revenues * diag(ownerPre))) / revenues

      measure <- prod_weights * ((marginsCand - margins) / prices)
      measure <- sum((measure)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer to look  alpha <0, 0 < sOut < 1, sigma

    lowerB <- upperB <- rep(0, length(parmsStart))
    upperB[-1] <- 1
    lowerB[2] <- 0.001

    if (output) {
      lowerB[1] <- -Inf
      upperB[1] <- -1e-10
    } else {
      lowerB[1] <- 1e-10
      upperB[1] <- Inf
    }

    minTheta <- optim(parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )


    minAlpha <- minTheta$par[1]
    names(minAlpha) <- "alpha"

    shareOut <- minTheta$par[2]


    minSigma <- as.numeric(isSingletonNest)
    minSigma[!isSingletonNest] <- minTheta$par[-c(1, 2)]


    minSigmaOut <- minSigma
    minSigma <- minSigma[nests]
    names(minSigmaOut) <- levels(nests)


    meanval <-
      log(shares * (1 - shareOut)) - log(shareOut) -
      minAlpha * (prices - object@priceOutside) +
      (minSigma - 1) * log(sharesNests)


    names(meanval) <- object@labels


    object@slopes <- list(alpha = minAlpha, sigma = minSigmaOut, meanval = meanval)
    object@shareInside <- 1 - shareOut

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Auction2ndLogit",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    mktElast <- object@mktElast
    output <- object@output
    outSign <- ifelse(output, 1, -1)

    firmShares <- drop(ownerPre %*% shares)
    shareOut <- 1 - object@shareInside
    idxShare <- if (is.na(idx)) shareOut else shares[idx]
    if (any(!is.finite(firmShares) | firmShares <= 0 | firmShares >= 1))
      stop("Each pre-merger bidder must have a win probability strictly between zero and one.")
    if (any(is.infinite(margins) | is.nan(margins)))
      stop("Conditional margins must be finite where observed.")

    # The conditional markup is linear in 1/alpha. Scale each observed
    # residual by its price as before. With no prices the markup moments
    # are already comparable in common currency units.
    use <- !is.na(margins) & prod_weights > 0
    if (anyNA(prices) && !all(is.na(prices)))
      stop("Supply all transaction prices or omit prices for level-margin calibration.")
    if (any(!is.finite(prices[use]) | prices[use] == 0) && !all(is.na(prices)))
      stop("Observed transaction prices used for calibration must be finite and nonzero.")
    scale <- if (all(is.na(prices))) 1 else prices[use]
    q <- firmShares[use]
    x <- prod_weights[use] * outSign * log1p(-q) / q / scale
    y <- prod_weights[use] * margins[use] / scale
    if (!is.na(mktElast)) {
      avgPrice <- .weighted_avg_price(object, prices, shares)
      if (!is.finite(avgPrice) || avgPrice == 0)
        stop("The elasticity moment requires a finite, nonzero average price.")
      x <- c(x, mktElast / avgPrice)
      y <- c(y, shareOut)
    }
    inverse <- sum(x * y) / sum(x * x)
    if (!is.finite(inverse) || inverse * outSign >= 0)
      stop("A positive-weight informative margin or elasticity is required to identify the slope.")
    minAlpha <- 1 / inverse
    if (!is.finite(minAlpha)) stop("The fitted slope is outside the numeric range.")

    meanval <- log(shares) - log(idxShare)

    names(meanval) <- object@labels

    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    object@mktSize <- object@insideSize / object@shareInside


    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Auction2ndLogitALM",
  definition = function(object) {
    ## Uncover Demand Coefficents

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    output <- object@output
    outSign <- ifelse(output, 1, -1)

    avgPrice <- .weighted_avg_price(object, prices, shares)

    ## Minimize the distance between observed and predicted margins
    minD <- function(theta) {
      alpha <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)
      firmProbs <- drop(ownerPre %*% probs)

      m1 <- mktElast / (alpha * avgPrice) - sOut
      m2 <- prod_weights * ((outSign * log(1 - firmProbs) / (alpha * firmProbs) - margins) / prices)

      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer to look for alpha <0 (output) or >0 (input), and 0 < sOut < 1
    if (output) {
      # Output market: alpha < 0
      lowerB <- c(-Inf, 0.001)
      upperB <- c(-1e-10, 0.99)
    } else {
      # Input market: alpha > 0
      lowerB <- c(1e-10, 0.001)
      upperB <- c(Inf, 0.99)
    }

    if (!is.na(mktElast)) {
      upperB[1] <- mktElast / avgPrice
    }

    if (all(is.na(prices))) {
      shape <- function(outside) {
        prob <- drop(ownerPre %*% shares) * (1 - outside)
        list(markup = -log1p(-prob) / prob)
      }
      minTheta <- .auction_unpriced_fit(object, shape, 1L, lowerB[2], upperB[2],
                                        object@control.slopes)
    } else {
      minTheta <- BBoptim(object@parmsStart, minD,
        method = "L-BFGS-B",
        lower = lowerB, upper = upperB, quiet = TRUE,
        control = object@control.slopes
      )

      if (minTheta$convergence != 0) {
        warning("'calcSlopes' nonlinear solver may not have successfully converged. Reason: '", minTheta$message, "'")
      }
      minTheta <- minTheta$par
    }

    if (isTRUE(all.equal(minTheta[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")
      idx <- which.max(shares)
      meanval <- log(shares) - log(shares[idx])
      minTheta[2] <- 0
      object@normIndex <- idx
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2])
    }
    if (isTRUE(all.equal(minTheta[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    names(meanval) <- object@labels


    object@slopes <- list(alpha = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@mktSize <- object@insideSize / object@shareInside


    return(object)
  }
)

# The portfolio FOCs imply a common dollar markup within a wholly owned
# portfolio. In units of the mean price, b = |alpha| * meanPrice and
# h = |market elasticity| satisfy b * s0 = h. For an anchor with
# conditional portfolio share S and relative price r, 1/(margin*r)
# equals b*(1-S) + S*h.
.flat_logit_alm_parameters <- function(object) {
  price <- object@prices
  shares <- object@shares
  owner <- object@ownerPre
  margins <- object@margins
  # Legacy bertrand.alm objects omit the optional product weights.
  if (!length(object@weights)) object@weights <- rep(1, length(price))
  weight <- .product_weights(object)
  used <- which(!is.na(margins) & weight > 0)
  meanPrice <- .weighted_avg_price(object, price, shares)
  if (!length(used) || !is.finite(meanPrice) || meanPrice <= 0 ||
      any(!is.finite(price[used]) | price[used] <= 0)) {
    stop("Flat Logit ALM requires a positive mean price and an observed margin with positive weight and price.")
  }
  r <- price[used] / meanPrice
  h <- abs(object@mktElast)
  sign <- if (object@output) -1 else 1
  lowerOutside <- 0.001
  upperOutside <- 0.99

  if (length(used) == 1L && is.finite(h) && margins[used] > 0) {
    portfolio <- owner[used, ] == 1
    # Every member must internalize precisely the same full portfolio.
    if (portfolio[used] && all(owner[portfolio, , drop = FALSE] ==
                               rep(portfolio, each = sum(portfolio)))) {
      S <- sum(shares[portfolio])
      if (S < 1) {
        b <- (1 / (margins[used] * r) - S * h) / (1 - S)
        outside <- h / b
        if (is.finite(b) && b > 0 && outside >= lowerOutside && outside <= upperOutside) {
          return(c(sign * b / meanPrice, outside))
        }
      }
    }
  }

  # Normalize price units in both the parameters and the moments. Keep
  # the relative inverse-price weighting of observed proportional margins.
  # Dividing the portfolio FOCs by own share avoids tiny revenue pivots.
  shareOwner <- sweep(owner, 2L, shares, "*")
  own <- diag(owner)
  kernel0 <- diag(own, nrow = length(own))
  objective <- function(theta) {
    b <- theta[1L]
    outside <- theta[2L]
    kernel <- kernel0 - (1 - outside) * shareOwner
    factor <- tryCatch(solve(kernel, own), error = function(e) MASS::ginv(kernel) %*% own)
    predicted <- as.numeric(factor)[used] / (b * r)
    residual <- weight[used] * (predicted - margins[used]) / r
    if (is.finite(h)) residual <- c(residual, h / b - outside)
    sum((100 * residual)^2)
  }

  control <- object@control.slopes
  if (is.null(control$ndeps)) control$ndeps <- rep(1e-6, 2L)
  start <- c(sign * object@parmsStart[1L] * meanPrice, object@parmsStart[2L])
  # A zero first margin makes the legacy constructor's default start infinite.
  if (!is.finite(start[1L])) start[1L] <- 1
  minSlope <- if (is.finite(h)) max(1e-10, h) else 1e-10
  fit <- optim(start, objective, method = "L-BFGS-B",
               lower = c(minSlope, lowerOutside), upper = c(Inf, upperOutside),
               control = control)
  c(sign * fit$par[1L] / meanPrice, fit$par[2L])
}

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitALM",
  definition = function(object) {
    shares <- object@shares
    prices <- object@prices
    priceOutside <- object@priceOutside
    minTheta <- .flat_logit_alm_parameters(object)

    if (isTRUE(all.equal(minTheta[2], 0.001, check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      priceOutside <- prices[idx]
      minTheta[2] <- 0
      object@normIndex <- idx

      meanval <- log(shares) - log(shares[idx]) - minTheta[1] * (prices - priceOutside)
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2]) - minTheta[1] * (prices - priceOutside)
    }

    if (isTRUE(all.equal(minTheta[2], 0.99, check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    names(meanval) <- object@labels


    object@slopes <- list(alpha = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize / object@shareInside

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "CES",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    shareInside <- object@shareInside
    insideSize <- object@insideSize
    diversion <- object@diversion
    mktElast <- object@mktElast
    output <- object@output

    shareOut <- 1 - shareInside

    ## uncover Numeraire Coefficients
    if (shareInside <= 1 && shareInside > 0) {
      alpha <- 1 / shareInside - 1
    } else {
      alpha <- NULL
    }

    ## if sum of shares is less than 1, add numeraire
    if (is.na(idx)) {
      idxShare <- 1 - sum(shares)
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    nprods <- length(shares)

    ## Scale cross-product profits by retention[j] / retention[i] once.
    retainedOwner <- .retention_owner_bertrand(ownerPre, getRetention(object, TRUE))

    ## Concentrated optimization: for any gamma, compute meanval analytically
    ## such that predicted shares exactly match observed shares.
    ## Then optimize over gamma alone to match margins.

    minD <- function(gamma) {
      ## Analytically compute meanval to perfectly fit shares
      meanval <- shares / (prices / idxPrice)^(1 - gamma)
      if (is.na(idx)) meanval <- meanval / idxShare

      predshares <- meanval * (prices / idxPrice)^(1 - gamma)
      predshares <- predshares / (is.na(idx) + sum(predshares))

      ## CES elasticity matrix: E[i,j] = (gamma-1)*s_j (off-diag), E[i,i] = -gamma + (gamma-1)*s_i
      elasticity <- (gamma - 1) * matrix(predshares, ncol = nprods, nrow = nprods, byrow = TRUE)
      diag(elasticity) <- -gamma + diag(elasticity)

      marginsCand <- .bertrand_revenue_margins(
        elasticity, retainedOwner, predshares, if (output) -1 else 1
      )

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      if (!is.na(mktElast)) {
        mktElastCand <- ifelse(output, 1, -1) * ((1 - gamma) * (1 - sum(predshares)) - 1)
        m2 <- mktElastCand - mktElast
        measure <- sum(c(m1, m2)^2, na.rm = TRUE)
      } else {
        measure <- sum(m1^2, na.rm = TRUE)
      }

      return(measure)
    }


    ## Set gamma search bounds
    if (output) {
      lowerG <- 1
      upperG <- 100
    } else {
      lowerG <- -20
      ## Elasticity matrix and margins are strictly positive only when gamma < -s_i/(1-s_i)
      min_gamma <- max(-shares / (1 - shares))
      upperG <- min_gamma - 0.01
    }

    ## Tighten gamma bound using market elasticity
    if (!is.na(mktElast)) {
      if (output) {
        lowerG <- max(lowerG, -mktElast)
      } else {
        upperG <- min(upperG, -mktElast)
      }
    }

    ## Use optimize() for 1D search over gamma
    minTheta <- optimize(minD, interval = c(lowerG, upperG))

    if (minTheta$objective > 1e-4) {
      warning("'calcSlopes' optimizer may not have found a good solution. Objective: ", minTheta$objective)
    }

    minGamma <- minTheta$minimum
    names(minGamma) <- "Gamma"

    ## Recover meanval from optimal gamma
    meanval <- shares / (prices / idxPrice)^(1 - minGamma)
    if (is.na(idx)) meanval <- meanval / idxShare
    if (!is.na(idx)) meanval <- meanval / meanval[idx]

    names(meanval) <- object@labels


    object@slopes <- list(alpha = alpha, gamma = minGamma, meanval = meanval)
    object@priceOutside <- idxPrice
    object@mktSize <- insideSize * (1 + alpha)


    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "BargainingCES",
  definition = function(object) {
    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    shareInside <- object@shareInside
    insideSize <- object@insideSize
    diversion <- object@diversion
    mktElast <- object@mktElast
    output <- object@output
    barg <- object@bargpowerPre

    shareOut <- 1 - shareInside

    if (shareInside <= 1 && shareInside > 0) {
      alpha <- 1 / shareInside - 1
    } else {
      alpha <- NULL
    }

    if (is.na(idx)) {
      idxShare <- 1 - sum(shares)
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    nprods <- length(shares)

    minD <- function(gamma) {
      meanval <- shares / (prices / idxPrice)^(1 - gamma)
      if (is.na(idx)) meanval <- meanval / idxShare
      predshares <- meanval * (prices / idxPrice)^(1 - gamma)
      predshares <- predshares / (is.na(idx) + sum(predshares))

      elasticity <- (gamma - 1) * matrix(predshares, ncol = nprods, nrow = nprods, byrow = TRUE)
      diag(elasticity) <- -gamma + diag(elasticity)

      elastInv <- try(solve(t(elasticity) * ownerPre), silent = TRUE)
      if (any(class(elastInv) == "try-error")) {
        elastInv <- MASS::ginv(t(elasticity) * ownerPre)
      }

      outSign <- ifelse(output, -1, 1)
      marginsCand <- (1 - barg) * outSign * as.vector(elastInv %*% (predshares * diag(ownerPre))) / predshares

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      if (!is.na(mktElast)) {
        mktElastCand <- ifelse(output, 1, -1) * ((1 - gamma) * (1 - sum(predshares)) - 1)
        m2 <- mktElastCand - mktElast
        measure <- sum(c(m1, m2)^2, na.rm = TRUE)
      } else {
        measure <- sum(m1^2, na.rm = TRUE)
      }

      return(measure)
    }

    if (output) {
      lowerG <- 1
      upperG <- 100
    } else {
      min_gamma <- max(-shares / (1 - shares))
      upperG <- min_gamma - 0.01
      lowerG <- -20
    }

    if (!is.na(mktElast)) {
      if (output) {
        lowerG <- max(lowerG, -mktElast)
      } else {
        upperG <- min(upperG, -mktElast)
      }
    }

    minTheta <- optimize(minD, interval = c(lowerG, upperG))

    if (minTheta$objective > 1e-4) {
      warning("'calcSlopes' optimizer may not have found a good solution. Objective: ", minTheta$objective)
    }

    minGamma <- minTheta$minimum
    names(minGamma) <- "Gamma"

    meanval <- shares / (prices / idxPrice)^(1 - minGamma)
    if (is.na(idx)) meanval <- meanval / idxShare
    if (!is.na(idx)) meanval <- meanval / meanval[idx]
    names(meanval) <- object@labels

    object@slopes <- list(alpha = alpha, gamma = minGamma, meanval = meanval)
    object@priceOutside <- idxPrice
    object@mktSize <- insideSize * (1 + alpha)

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "CESALM",
  definition = function(object) {
    ## Uncover Demand Coefficents

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    priceOutside <- object@priceOutside
    output <- object@output

    avgPrice <- .weighted_avg_price(object, prices, shares)

    nprods <- length(object@shares)

    ## Concentrated optimization over (gamma, sOut):
    ## For any (gamma, sOut), revenue shares inside are probs = shares * (1 - sOut)
    ## and the margin is determined solely by these probs and gamma.

    minD <- function(theta) {
      gamma <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)

      ## CES elasticity matrix: E[i,j] = (gamma-1)*s_j (off-diag), E[i,i] = -gamma + (gamma-1)*s_i
      elasticity <- (gamma - 1) * matrix(probs, ncol = nprods, nrow = nprods, byrow = TRUE)
      diag(elasticity) <- -gamma + diag(elasticity)

      elastInv <- try(solve(t(elasticity) * ownerPre), silent = TRUE)
      if (any(class(elastInv) == "try-error")) {
        elastInv <- MASS::ginv(t(elasticity) * ownerPre)
      }

      ## Bertrand FOC: margin = output * (E^T * O)^{-1} * (r * diag(O)) / r
      outSign <- ifelse(output, -1, 1)
      marginsCand <- outSign * as.vector(elastInv %*% (probs * diag(ownerPre))) / probs

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m2 <- (mktElast + 1) / (1 - gamma) - sOut

      measure <- sum((c(m1, m2) * 100)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer to look for gamma > 1 (output) or < 0 (input), and 0 < sOut < 1
    if (output) {
      # Output market: gamma > 1
      lowerB <- c(1, 0.001)
      upperB <- c(100, 0.99)
    } else {
      # Input market: gamma < 0
      # Elasticity matrix and margins are strictly positive only when gamma < -s_i/(1-s_i)
      min_gamma <- max(-shares / (1 - shares))
      lowerB <- c(-20, 0.001)
      upperB <- c(min_gamma - 0.01, 0.99)
    }

    if (!is.na(mktElast)) {
      if (output) {
        lowerB[1] <- max(lowerB[1], -mktElast)
      } else {
        upperB[1] <- min(upperB[1], -mktElast)
      }
    }

    minGamma <- optim(object@parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )$par

    if (isTRUE(all.equal(minGamma[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      object@normIndex <- idx
      priceOutside <- prices[idx]
      minGamma[2] <- 0

      meanval <- log(shares) - log(shares[idx]) + (minGamma[1] - 1) * (log(prices) - log(priceOutside))
    } else {
      meanval <- log(shares * (1 - minGamma[2])) - log(minGamma[2]) + (minGamma[1] - 1) * (log(prices) - log(object@priceOutside))
    }
    if (isTRUE(all.equal(minGamma[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    meanval <- exp(meanval)


    names(meanval) <- object@labels


    object@slopes <- list(alpha = 1 / (1 - minGamma[2]) - 1, gamma = minGamma[1], meanval = meanval)
    object@shareInside <- 1 - minGamma[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize * (1 + object@slopes$alpha)
    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "BargainingCESALM",
  definition = function(object) {
    ## Calibrate the underlying CES demand after removing buyer bargaining power
    ## from the observed margins.  Invoke the CESALM implementation directly so
    ## that its two-parameter (gamma, outside-share) optimizer and parmsStart
    ## handling are retained.
    scale <- 1 - object@bargpowerPre
    observed <- !is.na(object@margins)
    if (any(scale[observed] <= 0)) {
      stop("Observed margins cannot be calibrated when 'bargpowerPre' equals 1")
    }
    observed_margins <- object@margins
    object@margins[observed] <- object@margins[observed] / scale[observed]
    object <- methods::selectMethod("calcSlopes", "CESALM")(object)
    object@margins <- observed_margins
    object
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "CESNests",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    shareInside <- object@shareInside
    nests <- object@nests
    parmsStart <- object@parmsStart
    constraint <- object@constraint
    insideSize <- object@insideSize

    nestCnt <- tapply(prices, nests, length)


    isSingletonNest <- nestCnt == 1

    if (any(isSingletonNest)) {
      warning("Some nests contain only one product; their within-nest elasticities are not identified and are stored as 0.")
    }


    if (!constraint && length(parmsStart) == length(isSingletonNest) + 1L) {
      parmsStart <- parmsStart[c(TRUE, !isSingletonNest)] # always retain first element; this is
      # the initial value for price coefficient
    }

    ## Uncover price coefficient and mean valuation from margins and revenue shares


    nprods <- length(shares)

    ## identify which products have enough margin
    ## information to impute Bertrand margins
    isMargin <- matrix(margins, nrow = nprods, ncol = nprods, byrow = TRUE)
    isMargin[ownerPre == 0] <- 0
    isMargin <- !is.na(rowSums(isMargin))

    sharesNests <- tapply(shares, nests, sum)[nests]

    sharesNests <- shares / sharesNests


    ## back out the parameter on the numeraire, when appropriate
    if (shareInside < 1) {
      alpha <- 1 / shareInside - 1
    } else {
      alpha <- NULL
    }


    ## Estimate parameters by
    ## Minimizing the distance between observed and predicted margins
    minD <- function(theta) {
      gamma <- theta[1]

      sigma <- as.numeric(!isSingletonNest) # normalize singleton nest parms to 0
      sigma[!isSingletonNest] <- theta[-1]

      elast <- diag(sigma - gamma)

      elast <- elast[nests, nests]
      elast <- elast * matrix(sharesNests, ncol = nprods, nrow = nprods)
      elast <- elast + (gamma - 1) * matrix(shares, ncol = nprods, nrow = nprods)

      diag(elast) <- diag(elast) - sigma[nests]

      # marginsCand <- -1 * as.vector(MASS::ginv(elast * ownerPre) %*% (shares * diag(ownerPre))) / shares
      # measure <- sum((margins - marginsCand)^2,na.rm=TRUE)


      elast <- elast[isMargin, isMargin]
      shares <- shares[isMargin]
      ownerPre <- ownerPre[isMargin, isMargin]
      margins <- margins[isMargin]

      FOC <- (shares * diag(ownerPre)) + (elast * ownerPre) %*% (shares * margins)
      measure <- sum((prod_weights[isMargin] * FOC)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer to look for solutions where sigma_i > gamma > 1 for all i
    constrA <- diag(length(parmsStart))
    constrA[-1, 1] <- -1

    constrB <- rep(0, length(parmsStart))
    constrB[1] <- 1

    minTheta <- constrOptim(parmsStart, minD,
      grad = NULL, ui = constrA, ci = constrB,
      control = object@control.slopes
    )


    if (minTheta$convergence != 0) {
      warning("'calcSlopes' nonlinear solver did not successfully converge. Reason: '", minTheta$message, "'")
    }


    minGamma <- minTheta$par[1]
    names(minGamma) <- "Gamma"

    minSigma <- as.numeric(!isSingletonNest)
    minSigma[!isSingletonNest] <- minTheta$par[-1]


    minSigmaOut <- minSigma
    minSigma <- minSigma[nests]
    names(minSigmaOut) <- levels(nests)


    if (is.na(idx)) {
      idxShare <- 1 - sum(shares)
      idxShareNests <- 1
      idxPrice <- object@priceOutside
      idxSigma <- 0
    } else {
      idxShare <- shares[idx]
      idxShareNests <- sharesNests[idx]
      idxPrice <- prices[idx]
      idxSigma <- minSigma[idx]
    }


    meanval <-
      log(shares) - log(idxShare) + (minGamma - 1) *
        (log(prices) - log(idxPrice)) -
      (minSigma - minGamma) / (minSigma - 1) * log(sharesNests) +
      (idxSigma - minGamma) / (idxSigma - 1) * log(idxShareNests)

    meanval <- exp((minSigma - 1) / (minGamma - 1) * meanval)


    names(meanval) <- object@labels

    object@slopes <- list(alpha = alpha, gamma = minGamma, sigma = minSigmaOut, meanval = meanval)
    object@mktSize <- if (is.null(alpha)) insideSize else insideSize * (1 + alpha)

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "BargainingLogit",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    mktElast <- object@mktElast
    shareInside <- object@shareInside
    diversion <- object@diversion
    barg <- object@bargpowerPre
    output <- object@output
    outSign <- ifelse(output, -1, 1)


    if (is.na(idx)) {
      idxShare <- 1 - shareInside
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    ## Choose starting parameter values
    notMissing <- which(!is.na(margins))[1]

    ## Start at 50/50 Bargaining
    bargStart <- barg[notMissing]
    if (is.na(bargStart)) {
      bargStart <- 0.5
    }
    bargStart <- bargStart / (1 - bargStart)
    parmStart <- log(1 - shares[notMissing]) / (-1 * outSign * margins[notMissing] * prices[notMissing] * (1 - shares[notMissing]) * (bargStart * shares[notMissing] / (1 - shares[notMissing]) - log(1 - shares[notMissing])))

    mvalStart <- log(shares) - log(idxShare) - parmStart * (prices - idxPrice)
    if (!is.na(idx)) mvalStart <- mvalStart[-idx]
    parmStart <- c(parmStart, mvalStart)

    ## if any bargaining parameters are missing, set starting bargaining parameter to 0.5
    if (any(is.na(barg))) {
      parmStart <- c(parmStart, 0.5)
    }


    nprods <- length(shares)

    avgPrice <- .weighted_avg_price(object, prices, shares)


    nParm <- length(parmStart)
    ## identify which products have enough margin information
    ##  to impute Bertrand margins
    # isMargin    <- matrix(margins,nrow=nprods,ncol=nprods,byrow=TRUE)
    # isMargin[ownerPre==0]=0
    # isMargin    <- !is.na(rowSums(isMargin))


    ## Minimize the distance between observed and predicted margins
    minD <- function(theta) {
      alpha <- theta[1]

      if (any(is.na(barg))) {
        thisBarg <- theta[nParm]
        theta <- theta[-nParm]
        barg[is.na(barg)] <- thisBarg
      }

      if (!is.na(idx)) {
        meanval <- rep(0, nprods)
        meanval[-idx] <- theta[-1]
      } else {
        meanval <- theta[-1]
      }

      barg <- barg / (1 - barg)

      probs <- shares

      predshares <- exp(meanval + alpha * (prices - idxPrice))
      predshares <- predshares / (is.na(idx) + sum(predshares))

      preddiversion <- predshares / (1 - predshares)


      if (!is.na(mktElast)) {
        shareInside <- 1 - mktElast / (alpha * avgPrice)
        probs <- probs / sum(probs, na.rm = TRUE) * shareInside
      }

      ownerPreInv <- ownerPre
      # diag(ownerPreInv) <- -1*diag(ownerPreInv)
      ownerPreInv <- -1 * t(ownerPreInv * predshares)
      diag(ownerPreInv) <- diag(ownerPre) + diag(ownerPreInv)

      tmp <- try(solve(ownerPreInv), silent = TRUE)
      if (any(class(tmp) == "try-error")) {
        ownerPreInv <- MASS::ginv(ownerPreInv)
      } else {
        ownerPreInv <- tmp
      }

      marginsCand <- ownerPreInv %*% ((log(1 - predshares) * diag(ownerPre)) / (-1 * outSign * alpha * (barg * predshares / (1 - predshares) -
        log(1 - predshares))))
      marginsCand <- as.vector(marginsCand)
      m1 <- prod_weights * (((marginsCand / prices) - margins) / prices)
      m2 <- prod_weights * (predshares - probs)
      measure <- sum((c(m1, m2) * 100)^2, na.rm = TRUE)

      return(measure)
    }


    ##  Constrained optimizer to look for solutions where alpha<0,
    lowerB <- upperB <- c(1e6, rep(12, length(parmStart) - 1))
    lowerB <- lowerB * -1

    if (output) {
      upperB[1] <- -1e-5
    } else {
      lowerB[1] <- 1e-5
    }

    minTheta <- optim(parmStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )


    if (minTheta$convergence != 0) {
      warning("'calcSlopes' nonlinear solver may not have successfully converge. Reason: '", minTheta$message, "'")
    }


    # ui=diag(length(parmStart))
    # #ui[1,1] <- -1
    # if(!is.na(idx)){ui[-1,1] <- prices[-idx] - idxPrice}
    # else{ui[-1,1] <- prices - idxPrice}
    # ci_hi=rep(log(.9999/(1-.9999)), length(mvalStart))
    # ci_low=rep(log((1-.9999)/.9999), length(mvalStart))
    #
    # ui=rbind(-ui,ui[-1,])
    # ci=c(0,-ci_hi,ci_low)
    #
    # minTheta <- constrOptim(parmStart,minD,grad=NULL,ui=ui,ci=ci)
    #
    minAlpha <- minTheta$par[1]
    names(minAlpha) <- "alpha"

    if (any(is.na(barg))) {
      minBarg <- minTheta$par[nParm]
      minTheta$par <- minTheta$par[-nParm]
      object@bargpowerPre[is.na(barg)] <- object@bargpowerPost[is.na(object@bargpowerPost)] <- minBarg
    }

    if (is.na(idx)) {
      meanval <- minTheta$par[-1]
    } else {
      meanval <- rep(0, nprods)
      meanval[-idx] <- minTheta$par[-1]
    }

    names(meanval) <- object@labels


    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    if (any(is.na(barg))) {
      object@slopes$barg <- minBarg
    }

    object@priceOutside <- idxPrice
    object@mktSize <- object@insideSize / sum(shares)


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Bargaining2ndLogit",
  definition = function(object) {
    ## Uncover Demand Coefficents


    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    mktElast <- object@mktElast
    barg <- object@bargpowerPre
    output <- object@output
    outSign <- ifelse(output, -1, 1)


    avgPrice <- .weighted_avg_price(object, prices, shares)

    ## Uncover price coefficient and mean valuation from margins and revenue shares


    nprods <- length(shares)


    firmShares <- drop(ownerPre %*% shares)

    if (is.na(idx)) {
      idxShare <- 1 - object@shareInside
    } else {
      idxShare <- shares[idx]
    }

    shareOut <- 1 - object@shareInside

    ## Minimize the distance between observed and predicted  ex Ante margins
    minD <- function(alpha) {
      m1 <- mktElast / (alpha * avgPrice) - shareOut

      m2 <- prod_weights * ((((1 - barg) * (log(1 - firmShares) / (-1 * outSign * alpha * firmShares))) - margins) / prices)

      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      return(measure)
    }

    if (output) {
      bounds <- c(-1e6, 0)
    } else {
      bounds <- c(0, 1e6)
    }
    minAlpha <- optimize(minD, bounds,
      tol = object@control.slopes$reltol
    )$minimum


    meanval <- log(shares) - log(idxShare)

    names(meanval) <- object@labels

    object@slopes <- list(alpha = minAlpha, meanval = meanval)
    object@mktSize <- object@insideSize / object@shareInside


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "BargainingLogitALM",
  definition = function(object) {
    ## Uncover Demand Coefficients for Bargaining Model with ALM

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    priceOutside <- object@priceOutside
    output <- object@output
    outSign <- ifelse(output, -1, 1)
    barg <- object@bargpowerPre

    avgPrice <- .weighted_avg_price(object, prices, shares)
    nprods <- length(object@shares)

    ## Transform bargaining power for use in margin formula
    bargTransform <- barg / (1 - barg)

    ## Objective function: minimize distance between observed and predicted margins
    minD <- function(theta) {
      alpha <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)

      ## Calculate predicted shares from mean valuations
      predshares <- probs
      preddiversion <- predshares / (1 - predshares)

      ## Bargaining ownership matrix
      ownerPreInv <- ownerPre
      ownerPreInv <- -1 * t(ownerPreInv * predshares)
      diag(ownerPreInv) <- diag(ownerPre) + diag(ownerPreInv)

      tmp <- try(solve(ownerPreInv), silent = TRUE)
      if (any(class(tmp) == "try-error")) {
        ownerPreInv <- MASS::ginv(ownerPreInv)
      } else {
        ownerPreInv <- tmp
      }

      ## Bargaining margin formula
      marginsCand <- ownerPreInv %*% ((log(1 - predshares) * diag(ownerPre)) /
        (-1 * outSign * alpha * (bargTransform * predshares / (1 - predshares) -
          log(1 - predshares))))
      marginsCand <- as.vector(marginsCand) / prices

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m2 <- mktElast / (avgPrice * alpha) - sOut
      measure <- sum((c(m1, m2) * 100)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer: alpha < 0 (output) or > 0 (input), and 0 < sOut < 1
    if (output) {
      lowerB <- c(-Inf, 0.001)
      upperB <- c(-1e-10, 0.99)
    } else {
      lowerB <- c(1e-10, 0.001)
      upperB <- c(Inf, 0.99)
    }

    if (!is.na(mktElast)) {
      upperB[1] <- mktElast / avgPrice
    }

    ## An exactly calibrated start has zero residual.  L-BFGS-B can report a
    ## line-search failure there because its finite-difference gradient is
    ## roundoff noise, so retain that verified root without optimizing.
    if (all(object@parmsStart > lowerB &
            object@parmsStart < upperB) &&
        is.finite(minD(object@parmsStart)) &&
        minD(object@parmsStart) < 1e-20) {
      minTheta <- object@parmsStart
    } else {
      fit <- optim(object@parmsStart, minD,
        method = "L-BFGS-B",
        lower = lowerB, upper = upperB,
        control = object@control.slopes
      )
      if (fit$convergence != 0) {
        warning("'calcSlopes' nonlinear solver may not have successfully converged. Reason: '", fit$message, "'")
      }
      minTheta <- fit$par
    }

    # Handle edge cases
    if (isTRUE(all.equal(minTheta[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")
      idx <- which.max(shares)
      priceOutside <- prices[idx]
      minTheta[2] <- 0
      object@normIndex <- idx
      meanval <- log(shares) - log(shares[idx]) - minTheta[1] * (prices - priceOutside)
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2]) - minTheta[1] * (prices - priceOutside)
    }

    if (isTRUE(all.equal(minTheta[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }

    names(meanval) <- object@labels

    object@slopes <- list(alpha = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize / object@shareInside

    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "getParms",
  signature = "Bertrand",
  definition = function(object, digits = 10) {
    if (is.list(object@slopes)) {
      result <- lapply(object@slopes, round, digits = digits)
    } else {
      result <- list(
        slopes = round(object@slopes, digits),
        intercepts = round(object@intercepts, digits)
      )
    }

    result$mc <- round(calcMC(object, preMerger = TRUE), digits)

    return(result)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "getNestsParms",
  signature = "PCAIDSNests",
  definition = function(object) {
    nests <- object@nests

    nNests <- nlevels(nests)

    labels <- levels(nests)

    nestWeights <- diag(nNests)
    nestWeights[upper.tri(nestWeights)] <- nestWeights[lower.tri(nestWeights)] <- object@nestsParms

    dimnames(nestWeights) <- list(labels, labels)

    return(nestWeights)
  }
)

.getNestSigma <- function(object) {
  sigma <- object@slopes$sigma
  if (is.null(sigma)) {
    stop("Nesting parameters have not been calibrated")
  }

  result <- matrix(sigma, ncol = 1)
  colnames(result) <- "sigma"
  rownames(result) <- names(sigma)

  return(result)
}

#' @rdname Params-Methods
#' @export
setMethod(
  f = "getNestsParms",
  signature = "LogitNests",
  definition = function(object) {
    .getNestSigma(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "getNestsParms",
  signature = "Auction2ndLogitNests",
  definition = function(object) {
    .getNestSigma(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "getNestsParms",
  signature = "CESNests",
  definition = function(object) {
    .getNestSigma(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "LogitCournotALM",
  definition = function(object) {
    ## Uncover Demand Coefficents

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    priceOutside <- object@priceOutside
    output <- object@output
    outSign <- ifelse(output, -1, 1)

    avgPrice <- .weighted_avg_price(object, prices, shares)

    nprods <- length(object@shares)

    minD <- function(theta) {
      alpha <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)

      # For Cournot, the margin formula is:
      # margins = output * (1 + sharesFirm / idxShare) / alpha
      # where sharesFirm = owner %*% shares and idxShare is the outside share

      sharesFirm <- as.numeric(ownerPre %*% probs)

      # Predicted margins using Cournot FOC
      # calcMargins returns proportional margins (margin/price), so we need to match that
      # Formula: margins = (1 + sharesFirm / outsideShare) / (alpha * price)
      marginsCand <- outSign * (1 + sharesFirm / sOut) / (alpha * prices)

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m2 <- mktElast / (alpha * avgPrice) - sOut

      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer to look for alpha <0 (output) or >0 (input), and 0 < sOut < 1
    if (output) {
      # Output market: alpha < 0
      lowerB <- c(-Inf, 0.001) # sOut must be at least 0.1% to avoid numerical issues
      upperB <- c(-1e-10, 0.99)
    } else {
      # Input market: alpha > 0
      lowerB <- c(1e-10, 0.001) # sOut must be at least 0.1% to avoid numerical issues
      upperB <- c(Inf, 0.99)
    }


    if (!is.na(mktElast)) {
      upperB[1] <- mktElast / avgPrice
    }

    minTheta <- optim(object@parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )$par

    if (isTRUE(all.equal(minTheta[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      shares[idx]
      priceOutside <- prices[idx]
      minTheta[2] <- 0
      object@normIndex <- idx

      meanval <- log(shares) - log(shares[idx]) - minTheta[1] * (prices - priceOutside)
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2]) - minTheta[1] * (prices - priceOutside)
    }

    if (isTRUE(all.equal(minTheta[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    names(meanval) <- object@labels


    object@slopes <- list(alpha = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize / object@shareInside

    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "CESCournot",
  definition = function(object) {
    ## Uncover Demand Coefficients

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    shareInside <- object@shareInside
    insideSize <- object@insideSize
    diversion <- object@diversion
    mktElast <- object@mktElast
    output <- object@output

    shareOut <- 1 - shareInside

    ## uncover Numeraire Coefficients
    if (shareInside <= 1 && shareInside > 0) {
      alpha <- 1 / shareInside - 1
    } else {
      alpha <- NULL
    }

    ## if sum of shares is less than 1, add numeraire
    if (is.na(idx)) {
      idxShare <- 1 - sum(shares)
      idxPrice <- object@priceOutside
    } else {
      idxShare <- shares[idx]
      idxPrice <- prices[idx]
    }

    nprods <- length(shares)
    outSign <- ifelse(output, -1, 1)

    ## Concentrated optimization: for any gamma, compute meanval analytically
    ## such that predicted shares exactly match observed shares.
    ## Then optimize over gamma alone to match margins.

    minD <- function(gamma) {
      ## Analytically compute meanval to perfectly fit shares
      meanval <- shares / (prices / idxPrice)^(1 - gamma)
      if (is.na(idx)) meanval <- meanval / idxShare

      predshares <- meanval * (prices / idxPrice)^(1 - gamma)
      predshares <- predshares / (is.na(idx) + sum(predshares))

      ## CES Cournot margin:
      firmShares <- as.numeric(ownerPre %*% predshares)
      safe_alpha <- if (is.null(alpha)) 0 else alpha
      denom <- gamma * (1 + gamma * safe_alpha)
      if (denom == 0) denom <- 1e-10
      outSign <- ifelse(output, 1, -1)
      marginsCand <- outSign * (1 / gamma + ((gamma - 1) * (1 + safe_alpha) / denom) * firmShares)

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      if (!is.na(mktElast)) {
        mktElastCand <- ifelse(output, 1, -1) * ((1 - gamma) * (1 - sum(predshares)) - 1)
        m2 <- mktElastCand - mktElast
        measure <- sum(c(m1, m2)^2, na.rm = TRUE)
      } else {
        measure <- sum(m1^2, na.rm = TRUE)
      }

      return(measure)
    }


    ## Set gamma search bounds
    if (output) {
      lowerG <- 1
      upperG <- 100
    } else {
      lowerG <- -20
      ## Elasticity matrix and margins are strictly positive only when gamma < -s_i/(1-s_i)
      min_gamma <- max(-shares / (1 - shares))
      upperG <- min_gamma - 0.01
    }

    if (!is.na(mktElast)) {
      if (output) {
        lowerG <- max(lowerG, -mktElast)
      } else {
        upperG <- min(upperG, -mktElast)
      }
    }

    ## Use optimize() for 1D search over gamma
    minTheta <- optimize(minD, interval = c(lowerG, upperG))

    if (minTheta$objective > 1e-4) {
      warning("'calcSlopes' optimizer may not have found a good solution. Objective: ", minTheta$objective)
    }

    minGamma <- minTheta$minimum
    names(minGamma) <- "Gamma"

    ## Recover meanval from optimal gamma
    meanval <- shares / (prices / idxPrice)^(1 - minGamma)
    if (is.na(idx)) meanval <- meanval / idxShare
    if (!is.na(idx)) meanval <- meanval / meanval[idx]

    names(meanval) <- object@labels


    object@slopes <- list(alpha = alpha, gamma = minGamma, meanval = meanval)
    object@priceOutside <- idxPrice
    object@mktSize <- insideSize * (1 + alpha)


    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "CESCournotALM",
  definition = function(object) {
    ## Uncover Demand Coefficients

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    priceOutside <- object@priceOutside
    output <- object@output

    nprods <- length(object@shares)


    minD <- function(theta) {
      gamma <- theta[1]
      sOut <- theta[2]


      probs <- shares * (1 - sOut)

      ## CES Cournot margin (positive for both output and input markets):
      firmShares <- as.numeric(ownerPre %*% probs)
      alpha_cand <- sOut / (1 - sOut)
      denom <- gamma * (1 + gamma * alpha_cand)
      if (denom == 0) denom <- 1e-10
      outSign <- ifelse(output, 1, -1)
      marginsCand <- outSign * (1 / gamma + ((gamma - 1) * (1 + alpha_cand) / denom) * firmShares)

      m1 <- prod_weights * ((marginsCand - margins) / prices)
      m2 <- (mktElast + 1) / (1 - gamma) - sOut

      measure <- sum((c(m1, m2) * 100)^2, na.rm = TRUE)


      return(measure)
    }

    ## Constrain optimizer to look for gamma > 1 (output) or < 1 (input), and 0 < sOut < 1
    if (output) {
      # Output market: gamma > 1
      lowerB <- c(1, 0.001)
      upperB <- c(100, 0.99)
    } else {
      # Input market: gamma < 0
      # Elasticity matrix and margins are strictly positive only when gamma < -s_i/(1-s_i)
      min_gamma <- max(-shares / (1 - shares))
      lowerB <- c(-20, 0.001)
      upperB <- c(min_gamma - 0.01, 0.99)
    }

    if (!is.na(mktElast)) {
      if (output) {
        lowerB[1] <- max(lowerB[1], -mktElast)
      } else {
        upperB[1] <- min(upperB[1], -mktElast)
      }
    }

    minGamma <- optim(object@parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )$par

    if (isTRUE(all.equal(minGamma[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      object@normIndex <- idx
      priceOutside <- prices[idx]
      minGamma[2] <- 0

      meanval <- log(shares) - log(shares[idx]) + (minGamma[1] - 1) * (log(prices) - log(priceOutside))
    } else {
      meanval <- log(shares * (1 - minGamma[2])) - log(minGamma[2]) + (minGamma[1] - 1) * (log(prices) - log(object@priceOutside))
    }
    if (isTRUE(all.equal(minGamma[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    meanval <- exp(meanval)


    names(meanval) <- object@labels


    object@slopes <- list(alpha = 1 / (1 - minGamma[2]) - 1, gamma = minGamma[1], meanval = meanval)
    object@shareInside <- 1 - minGamma[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize * (1 + object@slopes$alpha)
    return(object)
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Auction2ndCES",
  definition = function(object) {
    ## Uncover Demand Coefficients

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    idx <- object@normIndex
    mktElast <- object@mktElast
    output <- object@output

    nprods <- length(shares)

    firmShares <- drop(ownerPre %*% shares)

    if (is.na(idx)) {
      idxShare <- 1 - object@shareInside
    } else {
      idxShare <- shares[idx]
    }

    shareOut <- 1 - object@shareInside

    ## Minimize the distance between observed and predicted margins
    ## CES auction margin (proportional): L = 1 - (1-r_F)^(1/(gamma-1))
    ## For input markets (gamma < 1), the raw formula is negative;
    ## outSign corrects this to match positive observed margins.
    outSign <- ifelse(output, 1, -1)

    minD <- function(gamma) {
      m1 <- (mktElast + 1) / (1 - gamma) - shareOut

      marginsCand <- outSign * (1 - (1 - firmShares)^(1 / (gamma - 1)))
      if (any(!is.finite(marginsCand))) return(1e10)
      m2 <- prod_weights * ((marginsCand - margins) / prices)

      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      return(measure)
    }

    if (output) {
      bounds <- c(1 + 1e-6, 100)
    } else {
      bounds <- c(1e-6, 1 - 1e-6)
    }

    if (!is.na(mktElast)) {
      if (output) {
        bounds[1] <- max(bounds[1], -mktElast)
      } else {
        bounds[2] <- min(bounds[2], -mktElast)
      }
    }

    minGamma <- optimize(minD, bounds,
      tol = object@control.slopes$reltol
    )$minimum

    meanval <- shares / idxShare

    names(meanval) <- object@labels

    shareInside <- object@shareInside
    if (shareInside <= 1 && shareInside > 0) {
      alpha <- 1 / shareInside - 1
    } else {
      alpha <- NULL
    }

    object@slopes <- list(alpha = alpha, gamma = minGamma, meanval = meanval)
    object@mktSize <- object@insideSize / object@shareInside


    return(object)
  }
)

#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Bargaining2ndCES",
  definition = function(object) {
    ## Calibrate the underlying auction demand against margins net of bargaining
    ## power, matching calcMargins,Bargaining2ndCES.
    scale <- 1 - object@bargpowerPre
    observed <- !is.na(object@margins)
    if (any(scale[observed] <= 0)) {
      stop("Observed margins cannot be calibrated when 'bargpowerPre' equals 1")
    }
    observed_margins <- object@margins
    object@margins[observed] <- object@margins[observed] / scale[observed]
    object <- methods::selectMethod("calcSlopes", "Auction2ndCES")(object)
    object@margins <- observed_margins
    object
  }
)


#' @rdname Params-Methods
#' @export
setMethod(
  f = "calcSlopes",
  signature = "Auction2ndCESALM",
  definition = function(object) {
    ## Uncover Demand Coefficients

    ownerPre <- object@ownerPre
    shares <- object@shares
    margins <- object@margins
    prices <- object@prices
    prod_weights <- .product_weights(object)
    mktElast <- object@mktElast
    output <- object@output
    priceOutside <- object@priceOutside

    nprods <- length(shares)

    ## Minimize the distance between observed and predicted margins
    ## For input markets (gamma < 1), raw formula is negative; outSign corrects this.
    outSign <- ifelse(output, 1, -1)

    minD <- function(theta) {
      gamma <- theta[1]
      sOut <- theta[2]

      probs <- shares * (1 - sOut)
      firmProbs <- drop(ownerPre %*% probs)

      m1 <- (mktElast + 1) / (1 - gamma) - sOut

      ## CES auction margin: L = 1 - (1-r_F)^(1/(gamma-1))
      marginsCand <- outSign * (1 - (1 - firmProbs)^(1 / (gamma - 1)))
      if (any(!is.finite(marginsCand))) return(1e10)
      m2 <- prod_weights * ((marginsCand - margins) / prices)

      measure <- sum(c(m1, m2)^2, na.rm = TRUE)

      return(measure)
    }

    ## Constrain optimizer: gamma > 1 (output) or < 1 (input), and 0 < sOut < 1
    if (output) {
      lowerB <- c(1 + 1e-6, 0.001)
      upperB <- c(100, 0.99)
    } else {
      lowerB <- c(1e-10, 0.001)
      upperB <- c(1 - 1e-6, 0.99)
    }

    if (!is.na(mktElast)) {
      if (output) {
        lowerB[1] <- max(lowerB[1], -mktElast)
      } else {
        upperB[1] <- min(upperB[1], -mktElast)
      }
    }

    minTheta <- optim(object@parmsStart, minD,
      method = "L-BFGS-B",
      lower = lowerB, upper = upperB,
      control = object@control.slopes
    )$par

    if (isTRUE(all.equal(minTheta[2], lowerB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 0. Normalizing relative to largest good.")

      idx <- which.max(shares)
      object@normIndex <- idx
      priceOutside <- prices[idx]
      minTheta[2] <- 0

      meanval <- log(shares) - log(shares[idx]) + (minTheta[1] - 1) * (log(prices) - log(priceOutside))
    } else {
      meanval <- log(shares * (1 - minTheta[2])) - log(minTheta[2]) + (minTheta[1] - 1) * (log(prices) - log(object@priceOutside))
    }
    if (isTRUE(all.equal(minTheta[2], upperB[2], check.names = FALSE))) {
      warning("Estimated outside share is close to 1.")
    }


    meanval <- exp(meanval)

    names(meanval) <- object@labels


    object@slopes <- list(alpha = 1 / (1 - minTheta[2]) - 1, gamma = minTheta[1], meanval = meanval)
    object@shareInside <- 1 - minTheta[2]
    object@priceOutside <- priceOutside
    object@mktSize <- object@insideSize * (1 + object@slopes$alpha)

    return(object)
  }
)
