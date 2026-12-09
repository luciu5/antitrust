#' @title Logit, nested Logit and capacity Logit merger models
#' @name Logit-Functions
#' @aliases logit logit.nests logit.cournot logit.cournot.alm logit.nests.alm logit.cap logit.alm logit.cap.alm
#'
#' @description Calibrate Logit demand using product prices, quantity shares
#'   and available margins, then simulate how a merger changes prices. In
#'   the Bertrand model each firm sets prices for all products it owns.
#'   \code{logit.cournot} assumes that firms choose quantities. The functions
#'   on this page fit and solve the proposed change in one call. Use
#'   \code{\link{calibrate}} to reuse the fit across several proposals.
#' @param prices A length-k vector in common price units.
#' @param shares A length-k vector of quantity shares. In standard models
#'   these include the outside option in the denominator when there is one.
#'   For ALM, supply inside-only shares summing to one.
#' @param margins A length-k vector of proportional price-cost margins in
#'   output markets, or price-relative markdowns in input markets.
#'   \code{NA} indicates an unobserved moment. The relevant moments depend
#'   on the conduct and ownership.
#' @param revenueRetentionPre For \code{logit}, an optional positive seller revenue
#'   retention per product, or a common scalar. Named values match product labels.
#'   Margins are measured relative to retained revenue. The price coefficient
#'   uses retained-profit portfolio conditions at the observed prices.
#' @param diversions Optional k-by-k quantity diversion matrix with
#'   origins in rows, destinations in columns and diagonal \eqn{-1}.
#' @param nests A vector of length k assigning products to nests.
#' @param capacitiesPre Pre-merger product ceilings in units sold.
#'   The default is \code{rep(Inf, length(prices))}.
#' @param capacitiesPost Post-merger product ceilings, defaulting to
#'   \code{capacitiesPre}.
#' @param insideSize Total baseline inside quantity. The implied potential
#'   market size is this quantity divided by the total inside share. The
#'   capacity constructors require this input.
#' @param normIndex Index of the inside product whose mean utility is set
#'   to zero in a market with no outside good. The standard defaults
#'   select product 1 for shares summing to one (flat models use a
#'   numerical equality test), and \code{NA} for a modeled outside good.
#' @param ownerPre,ownerPost Length-k vectors of product owner labels or
#'   k-by-k ownership matrices, one for each state. Element i,j weights
#'   product j's profit in the choice for product i.
#' @param output TRUE (default) for an output market, FALSE for an input market.
#' @param mktElast Optional known market elasticity in supported ALM
#'   constructors; the default \code{NA_real_} leaves that moment missing.
#' @param mcDelta Length-k vector of proportional marginal-cost changes
#'   (zero by default); \code{-.10} is a 10 percent reduction.
#' @param subset Length-k logical vector of active post-merger products.
#'   The default includes every product.
#' @param constraint TRUE (default) estimates a common dissimilarity for
#'   multi-product nests. FALSE permits separate nest values.
#' @param priceOutside Outside-good price or payment, zero by default.
#' @param priceStart Price starting values for equilibrium, defaulting to
#'   \code{prices}.
#' @param isMax TRUE requests the applicable local maximum diagnostic.
#'   The default is FALSE.
#' @param parmsStart In flat or capacity ALM, the price coefficient then
#'   outside share. In nested Logit, the price coefficient then the nest
#'   parameters; nested ALM puts the outside share between them.
#'   On constrained nested routes use a single common nest parameter.
#'   Omission uses the constructor's starting rule, which may draw
#'   random nested starts.
#' @param control.slopes Calibration optimizer controls, passed to the
#'   class-specific \code{\link{calcSlopes}} method.
#' @param weights Nonnegative product weights. The default assigns one to each product.
#' @param solver In \code{logit}, \code{"nleqslv"} (default) uses the
#'   primary nonlinear FOC solver and fallback, while \code{"ag"} uses
#'   the aggregative-games method.
#' @param control.equ Equilibrium controls. The usual Logit price method
#'   uses \code{tol} and \code{maxit} for \code{nleqslv}, and the control
#'   list for the \code{BBsolve} fallback.
#' @param labels Length-k labels, defaulting to \code{"Prod1"}, etc.
#' @param ... Method-specific equilibrium solver arguments, commonly
#'   passed to the \code{BBsolve} fallback.
#'
#' @details Each buyer chooses at most one product. With an outside option,
#'   the probability of choosing product i is
#'   \eqn{s_i=\exp(v_i)/(1+\sum_j \exp(v_j))}, where
#'   \eqn{v_i=\delta_i+\alpha(p_i-p_0)}. Given a price coefficient,
#'   observed shares determine how attractive the inside products must be
#'   relative to the outside option. The share equations alone therefore
#'   cannot distinguish among price coefficients. Observed margins supply
#'   information about price sensitivity through the firms' equilibrium
#'   conditions. Bertrand pricing uses the sales gained or lost when a
#'   firm changes a price. Cournot competition uses the price changes
#'   induced by a change in output.
#'   Nested Logit puts products into groups of closer substitutes. The
#'   dissimilarity \eqn{\sigma_g} is in \eqn{(0,1]} for a multi-product
#'   nest, and a value of one gives the flat substitution restriction for
#'   that nest. Singleton values are unidentified and stored as one.
#'   The legacy nested constructors require at least one observed margin
#'   plus the number of non-singleton nests, even with a common parameter.
#'   Nested ALM requires one additional observed margin. More informative
#'   and appropriately distributed margins can matter even when this
#'   count is met.
#'
#'   The ALM variants use inside-only shares and infer the latent outside
#'   share with additional identifying information. Capacity versions
#'   require the observed inside sales scale so shares can be converted
#'   to units and compared with ceilings. Supply a margin for a binding
#'   product when its price first-order condition cannot recover its cost.
#'
#' @section Calibration equations:
#' For \code{logit.nests()}, let \eqn{g(i)} be product i's nest,
#' \eqn{S_g} its total quantity share, and \eqn{r_i=s_i/S_{g(i)}} the
#' within-nest share. With \eqn{u_i=\delta_i+\alpha p_i}, the nest index
#' and the two probabilities are
#' \deqn{H_g=\sum_{j\in g}\exp(u_j/\sigma_g),\qquad
#' r_i=\frac{\exp(u_i/\sigma_{g(i)})}{H_{g(i)}},\qquad
#' S_g=\frac{H_g^{\sigma_g}}{O+\sum_h H_h^{\sigma_h}}.}
#' The outside weight \eqn{O} is \eqn{\exp(\alpha p_0)} when the outside
#' good is present and zero otherwise. At given \eqn{\alpha} and
#' \eqn{\sigma}, the exact share inversion relative to a reference good k
#' in nest h is
#' \deqn{\delta_i=\log(S_{g(i)}/S_h)+\sigma_{g(i)}\log r_i
#' -\sigma_h\log r_k-\alpha(p_i-p_k).}
#' With an outside good use \eqn{S_h=s_0}, \eqn{r_k=1} and
#' \eqn{p_k=p_0}. Otherwise k is \code{normIndex}. In either case its
#' mean value is zero.
#'
#' The inversion is an identity for exactly matched shares.
#' \code{logit.nests()} instead fits \eqn{\alpha}, the free mean values,
#' and the dissimilarities jointly to shares, margins and any supplied
#' diversion ratios. For candidate shares, the quantity elasticity of
#' product i with respect to the price of j is
#' \deqn{E_{ij}=\alpha p_j\left[\frac{\mathbf{1}_{i=j}}{\sigma_{g(i)}}
#' -\mathbf{1}_{g(i)=g(j)}(1/\sigma_{g(i)}-1)r_j-s_j\right].}
#' With revenues \eqn{R_i=p_i s_i} and ownership weights
#' \eqn{\Omega_{ij}}, the predicted proportional margins \eqn{\hat m_i}
#' solve \eqn{R_i\Omega_{ii}+\sum_j \Omega_{ij}E_{ji}R_j\hat m_j=0}.
#' Predicted diversion from i to j is
#' \eqn{-E_{ji}s_j/(E_{ii}s_i)} for distinct products. The fit restricts
#' multi-product dissimilarities to \eqn{[10^{-3},1]}, with the same
#' value across those nests when \code{constraint = TRUE}. Singleton
#' dissimilarities are one.
#'
#' @return An S4 model containing fitted parameters, costs and the two
#'   market states. The base classes are \code{\linkS4class{Logit}},
#'   \code{\linkS4class{LogitNests}}, \code{\linkS4class{LogitCap}} and
#'   \code{\linkS4class{LogitCournot}}. ALM versions use the associated
#'   subclasses.
#' @seealso \code{\link{ces}}, \code{\link{calcMargins}}, \code{\link{diversion}},
#'   \code{\link{CV}}, \code{\link{supportedModels}}, \code{\link{counterfactual}}
#' @references Werden, G. and Froeb, L. (1994). The effects of mergers in
#'   differentiated products industries: structural merger policy and the
#'   Logit model. \emph{Journal of Law, Economics, and Organization},
#'   10, 407--426.
#'
#'   Froeb, L., Tschantz, S. and Crooke, P. (2003). Bertrand competition
#'   and capacity constraints: mergers among parking lots.
#'   \emph{Journal of Econometrics}, 113, 49--67.
#'
#' @examples
#' # Construct shares and margins for a market of independent firms.
#' p <- c(2, 2.2, 2.5)
#' s <- c(.25, .30, .20)
#' m <- -1 / (-2.5 * p * (1 - s))
#' result <- logit(p, s, m, ownerPre = c("A", "B", "C"),
#'   ownerPost = c("A", "A", "C"), insideSize = 100)
#' calcPriceDelta(result)
#' diversion(result, revenue = FALSE)
#'
#' @include LinearFunctions.R
NULL

#' @rdname Logit-Functions
#' @export
logit <- function(prices, shares, margins, diversions,
                  ownerPre, ownerPost,
                  output = TRUE,
                  weights = rep(1, length(shares)),
                  normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                  mcDelta = rep(0, length(prices)),
                  subset = rep(TRUE, length(prices)),
                  insideSize = NA_real_,
                  priceOutside = 0,
                  priceStart = prices,
                  isMax = FALSE,
                  control.slopes,
                  control.equ,
                  labels = paste("Prod", 1:length(prices), sep = ""),
                  solver = c("nleqslv", "ag"),
                  ..., revenueRetentionPre = NULL) {
  solver <- match.arg(solver)

  if (missing(diversions)) {
    diversions <- matrix(NA, nrow = length(shares), ncol = length(shares))
  }

  ## Create Logit  container to store relevant data
  result <- new("Logit",
    prices = prices, shares = shares,
    margins = margins, diversion = diversions,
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
  if (!missing(control.equ)) {
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)

  ## Calculate Demand Slope Coefficients
  if (!is.null(revenueRetentionPre)) result <- setRetention(result, revenueRetentionPre)
  result <- calcSlopes(result)

  ## Calculate marginal cost
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)

  ## Solve Non-Linear System for Price Changes
  if (solver == "ag") {
    result@pricePre  <- calcPricesAG(result, preMerger = TRUE, isMax = isMax)
    result@pricePost <- calcPricesAG(result, preMerger = FALSE, isMax = isMax)
  } else {
    result@pricePre  <- calcPrices(result, preMerger = TRUE, isMax = isMax, ...)
    result@pricePost <- calcPrices(result, preMerger = FALSE, isMax = isMax, ...)
  }

  return(result)
}


#' @rdname Logit-Functions
#' @export
logit.cournot <- function(prices, shares, margins, diversions,
                          ownerPre, ownerPost,
                          output = TRUE,
                          weights = rep(1, length(shares)),
                          normIndex = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE)), 1, NA),
                          mcDelta = rep(0, length(prices)),
                          subset = rep(TRUE, length(prices)),
                          insideSize = NA_real_,
                          priceOutside = 0,
                          priceStart = prices,
                          isMax = FALSE,
                          control.slopes,
                          control.equ,
                          labels = paste("Prod", 1:length(prices), sep = ""),
                          ...) {
  if (missing(diversions)) {
    diversions <- matrix(NA, nrow = length(shares), ncol = length(shares))
  }

  ## Create Logit  container to store relevant data
  result <- new("LogitCournot",
    prices = prices, shares = shares,
    margins = margins, diversion = diversions,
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


#' @rdname Logit-Functions
#' @export
logit.cournot.alm <- function(prices, shares, margins,
                              ownerPre, ownerPost,
                              mktElast = NA_real_,
                              insideSize = NA_real_,
                              output = TRUE,
                              weights = rep(1, length(shares)),
                              mcDelta = rep(0, length(prices)),
                              subset = rep(TRUE, length(prices)),
                              priceOutside = 0,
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
    parmsStart[1] <- (ifelse(output, -1, 1)) / (margins[nm] * prices[nm] * (1 - shares[nm])) # ballpark alpha for starting values
  }


  ## Create LogitCournotALM  container to store relevant data
  result <- new("LogitCournotALM",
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


#' @rdname Logit-Functions
#' @export
logit.nests <- function(prices, shares, margins, diversions,
                        ownerPre, ownerPost,
                        output = TRUE,
                        weights = rep(1, length(shares)),
                        nests = rep(1, length(shares)),
                        normIndex = ifelse(sum(shares) < 1, NA, 1),
                        mcDelta = rep(0, length(prices)),
                        subset = rep(TRUE, length(prices)),
                        priceOutside = 0,
                        priceStart = prices,
                        isMax = FALSE,
                        constraint = TRUE,
                        parmsStart,
                        control.slopes,
                        control.equ,
                        labels = paste("Prod", 1:length(prices), sep = ""),
                        ...) {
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


  ## Create LogitNests  container to store relevant data
  result <- new("LogitNests",
    prices = prices, margins = margins, diversion = diversions,
    shares = shares, mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    nests = nests,
    output = output,
    normIndex = normIndex,
    parmsStart = parmsStart,
    constraint = constraint,
    priceStart = priceStart, shareInside = sum(shares),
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

#' @rdname Logit-Functions
#' @export
logit.nests.alm <- function(prices, shares, margins,
                            ownerPre, ownerPost,
                            nests = rep(1, length(shares)),
                            output = TRUE,
                            weights = rep(1, length(shares)),
                            mcDelta = rep(0, length(prices)),
                            subset = rep(TRUE, length(prices)),
                            priceOutside = 0,
                            priceStart = prices,
                            isMax = FALSE,
                            constraint = TRUE,
                            parmsStart,
                            control.slopes,
                            control.equ,
                            labels = paste("Prod", 1:length(prices), sep = ""),
                            ...) {
  nests <- factor(nests, levels = unique(nests)) # factor nests, keeping levels in the order in which they appear
  nNestParm <- sum(tapply(nests, nests, length) > 1) # count the number of  non-singleton nests
  nMargins <- length(margins[!is.na(margins)])
  maxNests <- nMargins - 2

  if (nNestParm > maxNests) {
    stop("Additional margins must be supplied in order to calibrate nesting parameters")
  }

  if (missing(parmsStart)) {
    nNests <- nlevels(nests)
    parmsStart <- runif(nNests + 2) # nesting parameter values are assumed to be between 0 and 1
    parmsStart[1] <- (ifelse(output, -1, 1)) * parmsStart[1] # price coefficient is assumed to be negative for output markets

    if (constraint) {
      parmsStart <- parmsStart[1:3]
    }
  }


  if (constraint && length(parmsStart) != 3) {
    stop("when 'constraint' is TRUE, 'parmsStart' must be a vector of length 3")
  } else if (!constraint && nNestParm + 2 != length(parmsStart)) {
    stop("when 'constraint' is FALSE, 'parmsStart' must be a vector of length ", nNestParm + 2)
  }

  ## Create Logit  container to store relevant data
  result <- new("LogitNestsALM",
    prices = prices, shares = shares,
    margins = margins,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    nests = nests,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    shareInside = sum(shares),
    parmsStart = parmsStart,
    constraint = constraint,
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


#' @rdname Logit-Functions
#' @export
logit.cap <- function(prices, shares, margins,
                      ownerPre, ownerPost,
                      capacitiesPre = rep(Inf, length(prices)),
                      capacitiesPost = capacitiesPre,
                      insideSize,
                      output = TRUE,
                      weights = rep(1, length(shares)),
                      normIndex = ifelse(sum(shares) < 1, NA, 1),
                      mcDelta = rep(0, length(prices)),
                      subset = rep(TRUE, length(prices)),
                      priceOutside = 0,
                      priceStart = prices,
                      isMax = FALSE,
                      control.slopes,
                      control.equ,
                      labels = paste("Prod", 1:length(prices), sep = ""),
                      ...) {
  ## Create LogitCap  container to store relevant data
  result <- new("LogitCap",
    prices = prices, shares = shares,
    margins = margins,
    capacitiesPre = capacitiesPre,
    capacitiesPost = capacitiesPost,
    insideSize = insideSize,
    normIndex = normIndex,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart, shareInside = sum(shares),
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


#' @rdname Logit-Functions
#' @export
logit.alm <- function(prices, shares, margins,
                      ownerPre, ownerPost,
                      mktElast = NA_real_,
                      insideSize = NA_real_,
                      output = TRUE,
                      weights = rep(1, length(shares)),
                      mcDelta = rep(0, length(prices)),
                      subset = rep(TRUE, length(prices)),
                      priceOutside = 0,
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
    parmsStart[1] <- (ifelse(output, -1, 1)) / (margins[nm] * prices[nm] * (1 - shares[nm])) # ballpark alpha for starting values
  }


  ## Create Logit  container to store relevant data
  result <- new("LogitALM",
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


#' @rdname Logit-Functions
#' @export
logit.cap.alm <- function(prices, shares, margins,
                          ownerPre, ownerPost,
                          capacitiesPre = rep(Inf, length(prices)),
                          capacitiesPost = capacitiesPre,
                          mktElast = NA_real_,
                          insideSize,
                          output = TRUE,
                          weights = rep(1, length(shares)),
                          mcDelta = rep(0, length(prices)),
                          subset = rep(TRUE, length(prices)),
                          priceOutside = 0,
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
    parmsStart[1] <- (ifelse(output, -1, 1)) / (margins[nm] * prices[nm] * (1 - shares[nm])) # ballpark alpha for starting values
  }


  ## Create LogitCap  container to store relevant data
  result <- new("LogitCapALM",
    prices = prices, shares = shares,
    margins = margins,
    capacitiesPre = capacitiesPre,
    capacitiesPost = capacitiesPost,
    mktElast = mktElast,
    insideSize = insideSize,
    ownerPre = ownerPre,
    ownerPost = ownerPost,
    output = output,
    mcDelta = mcDelta,
    subset = subset,
    weights = weights,
    priceOutside = priceOutside,
    priceStart = priceStart,
    parmsStart = parmsStart,
    shareInside = ifelse(isTRUE(all.equal(sum(shares), 1, check.names = FALSE, tolerance = 1e-3)), 1, sum(shares)),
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
