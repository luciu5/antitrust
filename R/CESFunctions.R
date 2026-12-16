#' @title CES and nested CES merger models
#' @name CES-Functions
#' @aliases ces ces.alm ces.nests ces.cournot ces.cournot.alm
#'
#' @description Calibrate a constant-elasticity-of-substitution demand
#'   system and solve an ownership or cost counterfactual. Use
#'   \code{\link{calibrate}} and \code{\link{simulate}} for a reusable fit.
#' @param prices A length-k vector of product prices.
#' @param shares A length-k vector of expenditure shares. Include the
#'   outside alternative in the denominator for a standard model with
#'   an outside good. For ALM use inside-only shares summing to one.
#' @param margins Length-k proportional margins for output markets, or
#'   price-relative markdowns for input markets. Use \code{NA} for
#'   unobserved margins where supported.
#' @param diversions An optional k-by-k diversion matrix, with origins
#'   in rows, destinations in columns, and diagonal \eqn{-1}.
#' @param nests Product group labels, defaulting to a single group.
#' @param ownerPre,ownerPost Length-k vectors of owners or k-by-k ownership
#'   matrices. Element i,j is the weight on j's profit when choosing for i.
#' @param output TRUE (default) for an output market, FALSE for an input
#'   market in constructors accepting this flag. Nested CES uses the
#'   output-market equations.
#' @param mktElast Optional market elasticity moment; \code{NA} by default
#'   in constructors accepting it.
#' @param normIndex Inside product whose mean value is normalized to one
#'   when shares sum to one. The default selects product 1 in that case
#'   and \code{NA} for a modeled outside good.
#' @param insideSize Total baseline inside expenditure. Supply it for
#'   market-level monetary and quantity outcomes.
#' @param mcDelta Length-k vector of proportional marginal-cost changes.
#'   The default is zero for every product.
#' @param subset Length-k logical vector identifying active products in the
#'   counterfactual. The default includes all products.
#' @param constraint TRUE (default) fits a common within-nest elasticity
#'   across multi-product nests; FALSE allows separate values.
#' @param priceOutside Outside-good price, defaulting to one.
#' @param priceStart Equilibrium price starting values, defaulting to
#'   observed prices.
#' @param isMax TRUE requests the applicable local profit-maximum check.
#'   The default is FALSE.
#' @param parmsStart In nested CES, start with \code{gamma > 1} followed
#'   by within-nest elasticities greater than \code{gamma}. Under the
#'   common-parameter restriction, give one within-nest start. In the
#'   flat ALM constructors, provide curvature then outside share.
#' @param labels Length-k labels, defaulting to \code{"Prod1"}, etc.
#' @param control.slopes Calibration optimizer controls used by the
#'   applicable \code{\link{calcSlopes}} method.
#' @param weights Nonnegative product weights, all one by default.
#' @param solver In \code{ces}, \code{"nleqslv"} (default) for the ordinary
#'   nonlinear solve, or \code{"ag"} for an aggregative-games solve.
#' @param control.equ Equilibrium controls for the primary nonlinear
#'   solver and \code{BBsolve} fallback as dispatched by \code{\link{calcPrices}}.
#' @param ... Additional method-specific solver arguments.
#'
#' @details Using product prices, revenue shares and margin information,
#'   \code{ces} recovers the elasticity of substitution and relative
#'   product quality under Bertrand pricing. Write \eqn{a_i} for a quality
#'   weight. A product's expenditure share is proportional to
#'   \eqn{a_i(p_i/p_0)^{1-\gamma}}, with \eqn{\gamma>1} in an output
#'   market. For a given elasticity, observed expenditure shares fix the
#'   relative quality weights. The margins help determine which elasticity
#'   is consistent with the assumed conduct. The differentiated Cournot
#'   constructor uses quantity-setting conditions for this comparison.
#'
#'   With positive outside expenditure, the outside good has quality weight
#'   one and price \code{priceOutside}. With no outside good, an inside
#'   product fixes the quality scale. The ALM variants use additional
#'   identifying information when only the shares among inside goods
#'   are observed.
#'
#'   Nested CES lets products in the same group be closer substitutes.
#'   Estimating separate elasticities for multi-product groups requires
#'   margins that distinguish substitution within and across groups.
#'   For a singleton there is no within-group substitution to measure,
#'   and \code{CESNests} stores zero for that parameter.
#'
#' @section Calibration equations:
#' For \code{ces.nests()}, let \eqn{w_i} be the expenditure share of
#' product i, \eqn{S_g=\sum_{i\in g}w_i} the nest share, and
#' \eqn{r_i=w_i/S_{g(i)}} the within-nest share. The candidate quantity
#' elasticities and the Bertrand pricing residual for product i are
#' \deqn{E_{ij}=(\sigma_{g(i)}-\gamma)\mathbf{1}_{g(i)=g(j)}r_j
#' +(\gamma-1)w_j-\sigma_{g(i)}\mathbf{1}_{i=j},\qquad
#' \Omega_{ii}w_i+\sum_j\Omega_{ij}E_{ji}w_jm_j.}
#' Here \eqn{\Omega_{ij}} is the ownership weight on j's profit in i's
#' pricing decision and \eqn{m_j} is j's observed proportional margin.
#' The optimizer minimizes squared product-weighted residuals on the
#' products with margins for their ownership-weighted pricing equations.
#' It imposes \eqn{\sigma_g>\gamma>1} for multi-product nests and by
#' default fits a common \eqn{\sigma_g} across them. Singleton parameters
#' are stored as zero.
#'
#' To invert the shares, let \eqn{a_i} be the quality weight and set
#' \eqn{H_g=\sum_{i\in g}a_i p_i^{1-\sigma_g}} and
#' \eqn{\kappa_g=(1-\gamma)/(1-\sigma_g)}. The within-nest share
#' and the nest share relative to a reference nest h obey
#' \deqn{r_i=\frac{a_i p_i^{1-\sigma_{g(i)}}}{H_{g(i)}},\qquad
#' \frac{S_g}{S_h}=\frac{H_g^{\kappa_g}}{H_h^{\kappa_h}}.}
#' After fitting the elasticities, these equations give
#' \deqn{a_i=r_i p_i^{\sigma_{g(i)}-1}
#' \left(H_h^{\kappa_h}\frac{S_{g(i)}}{S_h}\right)^{1/\kappa_{g(i)}}.}
#' With an outside good the reference nest is the outside singleton,
#' with share \eqn{S_h=1-\sum_i w_i} and weight
#' \eqn{H_h^{\kappa_h}=p_0^{1-\gamma}}. Otherwise use product k at
#' \code{normIndex} in nest h, set \eqn{a_k=1}, and evaluate
#' \eqn{H_h=p_k^{1-\sigma_h}/r_k}.
#'
#' @return \code{ces()}, \code{ces.alm()} and \code{ces.nests()} return
#'   \code{\linkS4class{CES}}, \code{\linkS4class{CESALM}} and
#'   \code{\linkS4class{CESNests}} results, respectively. The Cournot
#'   versions return \code{\linkS4class{CESCournot}} and
#'   \code{\linkS4class{CESCournotALM}}. All hold the baseline and solved
#'   counterfactual.
#' @seealso \code{\link{beer}}, \code{\link{logit}}, \code{\link{calcShares}}, \code{\link{CV}},
#'   \code{\link{bargaining.ces}}, \code{\link{auction2nd.ces}},
#'   \code{\link{supportedModels}}
#' @references Anderson, S., de Palma, A. and Thisse, J.-F. (1992).
#'   \emph{Discrete Choice Theory of Product Differentiation}. MIT Press.
#'
#'   Sheu, G. (2011). Price, quality, and variety: measuring gains
#'   from trade in differentiated products. Working paper.
#'
#' @examples
#' # The CES Bertrand FOC gives the baseline margins for single-product firms.
#' prices <- c(2.1, 2.5, 2.9)
#' shares <- c(.22, .29, .24)
#' margins <- 1 / (3 * (1 - shares) + shares)
#' result <- ces(prices, shares, margins, ownerPre = c("A", "B", "C"),
#'   ownerPost = c("A", "A", "C"), insideSize = 300)
#' calcPriceDelta(result)
#' calcShares(result, preMerger = FALSE, revenue = TRUE)
#'
#' @include BertrandFunctions.R
NULL

#' @rdname CES-Functions
#' @export
ces <- function(prices, shares, margins, diversions,
                ownerPre, ownerPost,
                output = TRUE,
                weights = rep(1, length(shares)),
                normIndex = ifelse(sum(shares) < 1, NA, 1),
                mktElast = NA_real_,
                insideSize = NA_real_,
                mcDelta = rep(0, length(prices)),
                subset = rep(TRUE, length(prices)),
                priceOutside = 1,
                priceStart = prices,
                isMax = FALSE,
                control.slopes,
                control.equ,
                labels = paste("Prod", 1:length(prices), sep = ""),
                solver = c("nleqslv", "ag"),
                ...) {
  solver <- match.arg(solver)

  if (missing(diversions)) {
    diversions <- matrix(NA, nrow = length(shares), ncol = length(shares))
  }

  ## Create CES  container to store relevant data
  result <- new("CES",
    prices = prices, shares = shares, margins = margins,
    diversion = diversions,
    normIndex = normIndex,
    mcDelta = mcDelta,
    mktElast = mktElast,
    insideSize = insideSize,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    output = output,
    priceStart = priceStart,
    shareInside = sum(shares), labels = labels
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

  .fit_ces_bertrand(result, solver, isMax, ...)
}

# Consume the calibration argument before forwarding solver controls.
.fit_ces_bertrand <- function(result, solver, isMax, ..., revenueRetentionPre = NULL) {
  if (!is.null(revenueRetentionPre)) result <- setRetention(result, revenueRetentionPre)
  result <- calcSlopes(result)
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)

  if (solver == "ag") {
    result@pricePre  <- calcPricesAG(result, preMerger = TRUE, isMax = isMax)
    result@pricePost <- calcPricesAG(result, preMerger = FALSE, isMax = isMax)
  } else {
    result@pricePre  <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
    result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)
  }

  return(result)
}


#' @rdname CES-Functions
#' @export
ces.alm <- function(prices, shares, margins,
                    ownerPre, ownerPost,
                    mktElast = NA_real_,
                    insideSize = NA_real_,
                    output = TRUE,
                    weights = rep(1, length(shares)),
                    mcDelta = rep(0, length(prices)),
                    subset = rep(TRUE, length(prices)),
                    priceOutside = 1,
                    priceStart = prices,
                    isMax = FALSE,
                    parmsStart,
                    control.slopes,
                    control.equ,
                    labels = paste("Prod", 1:length(prices), sep = ""),
                    ...) {
  if (missing(parmsStart)) {
    parmsStart <- rep(.1, 2)
    nm <- which(!is.na(margins))[1]
    ## CES Bertrand margin: m = 1/(gamma*(1-s) + s), so gamma = (1/m - s)/(1-s)
    ## This formula is the same for both output and input markets
    parmsStart[1] <- 1 / (margins[nm] * (1 - shares[nm])) - shares[nm] / (1 - shares[nm])
    ## For input markets, clamp gamma below singularity for all firms
    ## Singularity at gamma = -s_eff/(1-s_eff) where s_eff = s*(1-sOut)
    if (!output) {
      s_eff <- shares * (1 - parmsStart[2])
      min_gamma <- max(-s_eff / (1 - s_eff))
      parmsStart[1] <- min(parmsStart[1], min_gamma - 0.01)
    }
  }


  ## Create CES  container to store relevant data
  result <- new("CESALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    mktElast = mktElast,
    insideSize = insideSize,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
    parmsStart = parmsStart,
    labels = labels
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
  result@pricePre <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
  result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)

  return(result)
}


#' @rdname CES-Functions
#' @export
ces.nests <- function(prices, shares, margins,
                      ownerPre, ownerPost,
                      nests = rep(1, length(shares)),
                      normIndex = ifelse(sum(shares) < 1, NA, 1),
                      insideSize = NA_real_,
                      weights = rep(1, length(shares)),
                      mcDelta = rep(0, length(prices)),
                      subset = rep(TRUE, length(prices)),
                      priceOutside = 1,
                      priceStart = prices,
                      isMax = FALSE,
                      constraint = TRUE,
                      parmsStart,
                      control.slopes,
                      control.equ,
                      labels = paste("Prod", 1:length(prices), sep = ""),
                      ...) {
  nests <- factor(nests, levels = unique(nests))


  if (missing(parmsStart)) {
    nNests <- nlevels(nests)
    parmsStart <- cumsum(runif(nNests + 1, 1, 1.5)) # parameter values are assumed to be greater than 1

    if (constraint) {
      parmsStart <- parmsStart[1:2]
    }
  }

  ## Create CESNests  container to store relevant data
  result <- new("CESNests",
    prices = prices, shares = shares, margins = margins,
    mcDelta = mcDelta,
    insideSize = insideSize,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    nests = nests,
    normIndex = normIndex,
    parmsStart = parmsStart,
    priceStart = priceStart,
    constraint = constraint,
    shareInside = sum(shares), labels = labels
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
  result@pricePre <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
  result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)


  return(result)
}


#' @rdname CES-Functions
#' @export
ces.cournot <- function(prices, shares, margins, diversions,
                        ownerPre, ownerPost,
                        output = TRUE,
                        weights = rep(1, length(shares)),
                        normIndex = ifelse(sum(shares) < 1, NA, 1),
                        mktElast = NA_real_,
                        insideSize = NA_real_,
                        mcDelta = rep(0, length(prices)),
                        subset = rep(TRUE, length(prices)),
                        priceOutside = 1,
                        priceStart = prices,
                        isMax = FALSE,
                        control.slopes,
                        control.equ,
                        labels = paste("Prod", 1:length(prices), sep = ""),
                        ...) {
  if (missing(diversions)) {
    diversions <- matrix(NA, nrow = length(shares), ncol = length(shares))
  }

  ## Create CESCournot container to store relevant data
  result <- new("CESCournot",
    prices = prices, shares = shares, margins = margins,
    diversion = diversions,
    normIndex = normIndex,
    mcDelta = mcDelta,
    mktElast = mktElast,
    insideSize = insideSize,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    output = output,
    priceStart = priceStart,
    shareInside = sum(shares), labels = labels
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
  result@pricePre <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
  result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)

  return(result)
}


#' @rdname CES-Functions
#' @export
ces.cournot.alm <- function(prices, shares, margins,
                            ownerPre, ownerPost,
                            mktElast = NA_real_,
                            insideSize = NA_real_,
                            output = TRUE,
                            weights = rep(1, length(shares)),
                            mcDelta = rep(0, length(prices)),
                            subset = rep(TRUE, length(prices)),
                            priceOutside = 1,
                            priceStart = prices,
                            isMax = FALSE,
                            parmsStart,
                            control.slopes,
                            control.equ,
                            labels = paste("Prod", 1:length(prices), sep = ""),
                            ...) {
  if (missing(parmsStart)) {
    parmsStart <- rep(.1, 2)
    nm <- which(!is.na(margins))[1]
    ## CES Cournot margin starting value, same formula for output and input
    parmsStart[1] <- 1 / (margins[nm] * (1 - shares[nm])) - shares[nm] / (1 - shares[nm])
    ## For input markets, clamp gamma below singularity for all firms
    if (!output) {
      s_eff <- shares * (1 - parmsStart[2])
      min_gamma <- max(-s_eff / (1 - s_eff))
      parmsStart[1] <- min(parmsStart[1], min_gamma - 0.01)
    }
  }


  ## Create CESCournotALM container to store relevant data
  result <- new("CESCournotALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    mktElast = mktElast,
    insideSize = insideSize,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
    parmsStart = parmsStart,
    labels = labels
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
  result@pricePre <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
  result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)

  return(result)
}


#' @rdname Auction2ndLogit-Functions
#' @export
auction2nd.ces <- function(prices, shares, margins,
                           ownerPre, ownerPost,
                           output = TRUE,
                           weights = rep(1, length(shares)),
                           normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                           mcDelta = rep(0, length(prices)),
                           subset = rep(TRUE, length(prices)),
                           insideSize = NA_real_,
                           priceOutside = 1,
                           priceStart = prices,
                           control.slopes,
                           labels = paste("Prod", 1:length(prices), sep = "")) {
  ## Create Auction2ndCES container to store relevant data
  result <- new("Auction2ndCES",
    prices = prices, shares = shares,
    margins = margins,
    normIndex = normIndex,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    insideSize = insideSize,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
    labels = labels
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
auction2nd.ces.alm <- function(prices, shares, margins,
                               ownerPre, ownerPost,
                               mktElast = NA_real_,
                               insideSize = NA_real_,
                               output = TRUE,
                               weights = rep(1, length(shares)),
                               mcDelta = rep(0, length(prices)),
                               subset = rep(TRUE, length(prices)),
                               priceOutside = 1,
                               priceStart = prices,
                               parmsStart,
                               control.slopes,
                               labels = paste("Prod", 1:length(prices), sep = "")) {
  if (missing(parmsStart)) {
    parmsStart <- rep(.1, 2)
    nm <- which(!is.na(margins))[1]
    if (output) {
      parmsStart[1] <- 1 / (margins[nm] * (1 - shares[nm])) - shares[nm] / (1 - shares[nm])
    } else {
      parmsStart[1] <- 1 / (1 + margins[nm] * (1 - shares[nm]) / shares[nm])
    }
  }


  if (missing(prices)) {
    prices <- rep(NA_integer_, length(shares))
  }


  ## Create Auction2ndCESALM container to store relevant data
  result <- new("Auction2ndCESALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    mktElast = mktElast,
    insideSize = insideSize,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    output = output,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
    parmsStart = parmsStart,
    labels = labels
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
