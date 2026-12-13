#' @title Merger Simulation With User-Supplied Demand Parameters
#' @name Sim-Functions
#' @aliases sim
#' @description A compatibility and convenience constructor that simulates a
#' merger with user-supplied demand parameters under the
#' assumption that all firms in the market are playing either a
#' differentiated products Bertrand pricing game, Cournot quantity game,
#' 2nd price (score) auction, or bargaining game.
#' @description Let k denote the number of products produced by all firms below.
#'
#' @param prices A length k vector of product prices.
#' @param shares A length k vector of product shares. Only used for \sQuote{BLP} demand. See Details.
#' @param margins An optional length k vector of product margins. Required for demand systems that
#' calibrate costs from observed margins. Ignored for \sQuote{BLP} demand, where marginal costs are
#' recovered from observed prices and the estimated demand system.
#' @param supply A character string indicating how firms compete with one another. Valid
#' values are "moncom" (differentiated-product monopolistic competition), "bertrand" (Nash Bertrand), "cournot" (Nash Cournot), "auction2nd"
#' (2nd score auction), "bargaining", or "bargaining2nd".
#' @param demand A demand-system name for a complete supplied-parameter
#'   implementation. See \code{\link{supportedModels}} for the current
#'   demand/conduct combinations and their \code{specify} support.
#' @param demand.param  See Below.
#' @param ownerPre EITHER a vector of length k whose values
#'   indicate which firm produced a product pre-merger OR
#'   a k x k matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length k whose values
#'   indicate which firm produced a product after the merger OR
#'   a k x k matrix of post-merger ownership shares.
#' @param nests A length k vector identifying the nest that each
#'   product belongs to. Must be supplied when \sQuote{demand} equals \sQuote{CESNests} and
#'   \sQuote{LogitNests}.
#' @param capacities A length k vector of product capacities. Must be
#'   supplied when \sQuote{demand} equals \sQuote{LogitCap}.
#' @param mcDelta A vector of length k where each element equals the
#'   proportional change in a product's marginal costs due to
#'   the merger. Default is 0, which assumes that the merger does not
#'   affect any products' marginal cost.
#' @param subset A vector of length k where each element equals TRUE if
#'   the product indexed by that element should be included in the
#'   post-merger simulation and FALSE if it should be excluded. Default is a
#'   length k vector of TRUE.
#' @param insideSize A length 1 vector equal to total units sold if \sQuote{demand} equals "logit", or total revenues if
#' \sQuote{demand} equals "ces".
#' @param priceOutside A length 1 vector indicating the price of the
#'   outside good. This option only applies to the \sQuote{Logit} class and its child classes
#'   Default for \sQuote{Logit},\sQuote{LogitNests}, and \sQuote{LogitCap} is 0,
#'   and for \sQuote{CES} and \sQuote{CesNests} is 1.
#' @param priceStart A length k vector of starting values used to solve for
#'   equilibrium price. Default is the \sQuote{prices} vector for all values of
#'   demand except for \sQuote{AIDS}, which is set equal to a vector of 0s.
#' @param price_domain Counterfactual price domain. By default, input flat, nested, and capacity Logit
#'   and input BLP allow finite zero or negative rates. Other demand systems use
#'   positive prices. Set \code{price_domain = "positive"} to require positive rates.
#' @param bargpowerPre A length k vector of pre-merger bargaining power parameters. Values
#' must be between 0 (sellers have the power) and 1 (buyers the power). Ignored if \sQuote{supply} not equal
#' to "bargaining" or "bargaining2nd".
#' @param bargpowerPost A length k vector of post-merger bargaining power parameters. Values
#' must be between 0 (sellers have the power) and 1 (buyers the power). Default is \sQuote{bargpowerPre}.
#' Ignored if \sQuote{supply} not equal to "bargaining" or "bargaining2nd".
#' @param labels A k-length vector of labels. Default is \dQuote{Prod#}, where
#'   \sQuote{#} is a number between 1 and the length of \sQuote{prices}.
#' @param ... Additional options to feed to the
#'       optimizer used to solve for equilibrium prices.
#'
#' @details For a reusable structural fit, prefer \code{\link{specify}}
#' followed by \code{\link{counterfactual}} and \code{\link{simulate}}.
#' The supported combinations are complete implementations recorded by
#' \code{\link{supportedModels}}, not arbitrary demand-conduct pairings.
#'
#' Using user-supplied demand parameters,
#' \code{sim} simulates the effects of a merger in a market where
#' firms are playing a differentiated products pricing game.
#' Under \sQuote{supply = "moncom"}, each product uses its own demand
#' response and does not internalize strategic cross-product effects. Pure
#' ownership changes therefore have no strategic price effect, while cost,
#' demand, and product-set changes remain model-specific counterfactuals.
#' For flat CES, the direct perceived own elasticity is \code{-gamma}, not the
#' full share-adjusted diagonal returned by \code{elast()}. For BLP, the direct
#' perceived derivative is integrated over the existing consumer draws as
#' \code{sum_r w_r * alpha_r * s_jr}. Nested Logit/CES, Linear, LogLinear, AIDS,
#' and PCAIDS remain rejected because their package-specific nest,
#' expenditure, or quantity-game objects do not yet have a complete validated
#' MonCom lifecycle.
#'
#' The \sQuote{supply} parameter determines the type of competition.
#' When \sQuote{supply} equals \sQuote{cournot}, firms compete on quantities
#' rather than prices. Cournot competition is supported for \sQuote{Logit},
#' \sQuote{CES}, and \sQuote{BLP} demand systems. Second-score auction
#' competition is supported for Logit and CES, as are both bargaining modes.
#'
#' If \sQuote{demand} equals \sQuote{Linear}, \sQuote{LogLin}, or
#' \sQuote{AIDS}, then \sQuote{demand.param} must be a
#' list containing:
#' \describe{
#'   \item{slopes}{A k x k matrix of slope coefficients.}
#'   \item{intercepts}{A length-k vector of intercepts.}
#' }
#' Additionally, if \sQuote{demand} equals \sQuote{AIDS},
#' \sQuote{demand.param} must also contain:
#' \describe{
#'   \item{mktElast}{An estimate of aggregate market elasticity.}
#' }
#' For \sQuote{Linear} demand models, \code{sim} returns an error if
#' any intercepts are negative. For \sQuote{Linear}, \sQuote{LogLin},
#' and \sQuote{AIDS} models, \code{sim} returns an error if not all
#' diagonal elements of the slopes matrix are negative.
#'
#' If \sQuote{demand} equals \sQuote{Logit} or \sQuote{LogitNests}, then
#' \sQuote{demand.param} must equal a list containing:
#' \describe{
#'   \item{alpha}{The price coefficient.}
#'   \item{meanval}{A length-k vector of mean valuations. If none of the
#'   values of \sQuote{meanval} are zero, an outside good is assumed to exist.}
#' }
#'
#' If \sQuote{demand} equals \sQuote{BLP}, then
#' \sQuote{demand.param} must equal a list containing:
#' \describe{
#'   \item{alpha}{The mean price coefficient (or use alphaMean).}
#'   \item{meanval}{A length-k vector of mean valuations. If none of the
#'   values of \sQuote{meanval} are zero, an outside good is assumed to exist.
#'   If \sQuote{meanval} is not provided, then \sQuote{shares} must be supplied
#'   so that mean valuations can be recovered via BLP contraction mapping.}
#'   \item{sigma}{The standard deviation of the random coefficient on price,
#'   representing consumer heterogeneity in price sensitivity.}
#'   \item{sigmaNest}{Optional nesting parameter for the outside good: sigmaNest in (0,1]
#'   where sigmaNest=1 is flat logit (no nesting) and sigmaNest->0 means products are
#'   perfect substitutes within the nest. Default is 1.}
#'   \item{piDemog}{Optional vector of demographic coefficients for the price coefficient.
#'   Each element represents the interaction effect of a demographic variable with price.}
#'   \item{demogMean}{Optional: Vector of length equal to piDemog length, containing the mean
#'   of each demographic variable. Default is 0 (demeaned demographics). If demographics were
#'   demeaned in estimation, use 0; otherwise provide the actual mean.}
#'   \item{demogCov}{Optional: Covariance matrix (square, dimensions = length of piDemog)
#'   for demographic variables. Default is identity matrix (unit variance, independent).
#'   Should match the variance structure of demographics in your data. For a single
#'   demographic with variance sigma^2, use matrix(sigma^2, nrow=1, ncol=1).}
#'   \item{nDraws}{Number of Monte Carlo draws. The default for
#'     ordinary BLP Monte Carlo with no supplied points is 5,000.}
#'   \item{draws, integrationWeights}{Optional fixed draws and
#'     corresponding normalized weights for the one-factor rule.}
#'   \item{contractionTol, contractionMaxIter, contractionMethod}{For the
#'     legacy supplied-parameter contraction, tolerance and iteration
#'     budget (defaults \code{1e-10} and 1,200), and the default
#'     damped method or \code{"squarem"} acceleration with a damped
#'     fallback. The direct price-only adapter has separate controls.}
#'   \item{integration}{Integration rule: \code{"auto"},
#'   \code{"gauss-hermite"}, \code{"monte-carlo"}, or \code{"provided"}.
#'   Automatic integration uses Gauss-Hermite for at most two active Gaussian
#'   factors and Monte Carlo otherwise.}
#'   \item{nNodes}{Gauss-Hermite nodes per axis: 31 by default in one
#'   dimension and 15 by 15 in two dimensions.}
#'   \item{integrationPoints}{Optional numeric matrix of supplied standardized
#'   points for two-dimensional integration, one point per row.}
#'   \item{prodChar}{Optional: k x L matrix of L product characteristics for k products.}
#'   \item{beta}{Optional: Length-L vector of mean coefficients on product characteristics.}
#'   \item{sigmaChar}{Optional: Length-L vector of random coefficient standard deviations on characteristics.}
#'   \item{pi}{Optional: nDemog x L matrix of demographic interactions with characteristics.}
#' }
#' BLP price-only simulation defaults to Monte Carlo when no rule or
#' points are provided. To request the same deterministic rule as
#' price-only \code{\link{specify}}, set \code{integration = "auto"}.
#' Two-dimensional BLP integration is available for Bertrand, Cournot,
#' and monopolistic competition. BLP auction and bargaining use
#' price random coefficients via the price-only route.
#'
#' Note: The \sQuote{shares} argument is only used with \sQuote{BLP} demand.
#' If supplied for any other demand system, a warning will be issued but the function will proceed
#' (shares will be ignored). For \sQuote{BLP},
#' either \sQuote{meanval} must be provided in \sQuote{demand.param} OR \sQuote{shares}
#' must be supplied to the \code{sim} function to perform BLP contraction mapping.
#'
#' If \sQuote{demand} equals \sQuote{CES} or \sQuote{CESNests}, then
#' \sQuote{demand.param} must equal a list containing:
#' \describe{
#'   \item{gamma}{The price coefficient.}
#'   \item{alpha}{The coefficient on the numeraire good. May instead be
#'   calibrated using \sQuote{shareInside}.}
#'   \item{meanval}{A length-k vector of mean valuations. If none of the
#'   values of \sQuote{meanval} are zero, an outside good is assumed to exist.}
#'   \item{shareInside}{The budget share of all products in the
#'   market. Default is 1, meaning that all consumer wealth is spent on
#'   products in the market. May instead be specified using \sQuote{alpha}.}
#' }
#' If \sQuote{demand} equals \sQuote{LogitCap}, \sQuote{demand.param} must
#' contain \sQuote{alpha}, a finite length-k \sQuote{meanval} vector, and a
#' positive \sQuote{mktSize}. Capacities are compared with quantities implied
#' by those demand parameters; they are not used as demand shares. Margins
#' must be supplied for products that are exactly at capacity because their
#' marginal costs are not identified by an unconstrained first-order condition.
#' @return A solved S4 result of the class corresponding to the
#'   complete demand and conduct combination.
#' @seealso The S4 class documentation for: \code{\linkS4class{Linear}},
#' \code{\linkS4class{AIDS}}, \code{\linkS4class{LogLin}}, \code{\linkS4class{Logit}},
#' \code{\linkS4class{LogitNests}}, \code{\linkS4class{LogitCap}},
#' \code{\linkS4class{CES}}, \code{\linkS4class{CESNests}}
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#'
#' @examples
#' ## sim() is a supported convenience interface for supplied parameters.
#' ## Use specify() and simulate() for a reusable fit.
#' result <- sim(c(2, 2.2, 2.5), supply = "bertrand", demand = "Logit",
#'   demand.param = list(alpha = -2, meanval = c(.6, .4, .2)),
#'   ownerPre = c("A", "B", "C"), ownerPost = c("A", "A", "C"),
#'   insideSize = 100)
#' calcPrices(result, preMerger = FALSE)
#'
#' @include LogitFunctions.R
NULL


#' @rdname Sim-Functions
#' @noRd
.sim_legacy <- function(prices,
shares = NULL,
                margins = NULL,
                supply = c("bertrand", "moncom", "cournot", "auction2nd", "bargaining", "bargaining2nd"),
                demand = c("Linear", "AIDS", "LogLin", "Logit", "CES", "LogitNests", "CESNests", "LogitCap", "BLP", "LogitBLP", "CournotBLP"), demand.param,
                ownerPre, ownerPost, nests, capacities,
                mcDelta = rep(0, length(prices)),
                subset = rep(TRUE, length(prices)),
                insideSize = 1,
                priceOutside,
                priceStart,
                bargpowerPre = rep(0.5, length(prices)),
                bargpowerPost = bargpowerPre,
                labels = paste("Prod", 1:length(prices), sep = ""),
                diversions = NULL,
                output = NULL,
                solve_equilibrium = TRUE,
                revenueRetentionPre = NULL,
                revenueRetentionPost = NULL,
                ...) {
  supply_missing <- missing(supply)
  demand <- match.arg(demand)
  supply <- match.arg(supply)
  nprods <- length(prices)
  sim_weights <- rep(1, nprods)

  if (identical(demand, "LogitBLP")) {
    if (!supply_missing && !identical(supply, "bertrand")) {
      stop("'demand = \"LogitBLP\"' is only compatible with 'supply = \"bertrand\"'. Use 'demand = \"BLP\"' for explicit supply control.")
    }
    demand <- "BLP"
    supply <- "bertrand"
  } else if (identical(demand, "CournotBLP")) {
    if (!supply_missing && !identical(supply, "cournot")) {
      stop("'demand = \"CournotBLP\"' is only compatible with 'supply = \"cournot\"'. Use 'demand = \"BLP\"' for explicit supply control.")
    }
    demand <- "BLP"
    supply <- "cournot"
  }

  # Validate supply/demand combinations
  valid_combinations <- list(
    moncom = c("Logit", "CES", "BLP"),
    bertrand = c("Linear", "AIDS", "LogLin", "Logit", "CES", "LogitNests", "CESNests", "LogitCap", "BLP"),
    cournot = c("Logit", "CES", "BLP"),
    auction2nd = c("Logit", "CES"),
    bargaining = c("Logit", "CES"),
    bargaining2nd = c("Logit", "CES")
  )

  if (!(demand %in% valid_combinations[[supply]])) {
    stop(paste(supply, "/", demand, "currently not supported."))
  }


  if (missing(priceStart)) {
    if (demand == "AIDS") {
      priceStart <- runif(nprods)
    } else {
      priceStart <- prices
    }
  }

  ## Create placeholders values to fill required Class slots

  sharesProvided <- !is.null(shares) && !missing(shares)
  marginsProvided <- !missing(margins) && !is.null(margins)

  if (is.null(shares) || missing(shares)) {
    shares <- rep(1 / nprods, nprods)
  } else {
    if (length(shares) != nprods) {
      stop("'shares' must have the same length as 'prices'")
    }
    # Warn if shares provided for non-BLP demand
    if (demand != "BLP") {
      warning("'shares' argument is only used for BLP demand (for BLP contraction mapping). For '", demand, "', shares will be ignored.")
    }
  }

  if (is.null(margins) || missing(margins)) {
    margins <- rep(1 / nprods, nprods)
  } else {
    if (length(margins) != nprods) {
      stop("'margins' must have the same length as 'prices'")
    }
  }

  if (!missing(nests)) {
    nests <- factor(nests, levels = unique(nests))
  }


  ## general checks
  if (!is.list(demand.param)) {
    stop("'demand.param' must be a list.")
  }

  outputFlag <- TRUE
  if (!is.null(output) &&
      (!is.logical(output) || length(output) != 1L || is.na(output))) {
    stop("'output' must be a single logical value")
  }
  shareInside <- sum(shares)
  normIndex <- if (isTRUE(all.equal(sum(shares), 1, check.names = FALSE))) 1 else NA

  ## Checks and normalization for discrete-choice models
  if (demand == "BLP") {
    if (!("meanval" %in% names(demand.param)) && !sharesProvided) {
      stop("For BLP, either 'meanval' must be in 'demand.param' OR 'shares' must be provided. Cannot recover delta without observed shares.")
    }
    if ("meanval" %in% names(demand.param) &&
      (length(demand.param$meanval) != nprods || any(is.na(demand.param$meanval)))) {
      stop("'meanval' must be a length-k vector of product mean valuations. NAs not allowed.")
    }
    if (!("sigma" %in% names(demand.param)) || !is.numeric(demand.param$sigma) ||
      length(demand.param$sigma) != 1 || !is.finite(demand.param$sigma)) {
      stop("'demand.param' must contain 'sigma', a scalar parameter for price coefficient heterogeneity.")
    }
    if (!("meanval" %in% names(demand.param))) {
      message("Note: 'meanval' (delta) not provided for BLP. It will be recovered via BLP contraction from observed shares/prices.")
    }
    if (!("nDraws" %in% names(demand.param))) {
      demand.param$nDraws <- 5000
      message("'nDraws' not provided for BLP. Defaulting to 5000 draws.")
    }
    if (!("piDemog" %in% names(demand.param))) {
      demand.param$piDemog <- numeric(0)
    }
    demand.param$nDemog <- length(demand.param$piDemog)
    if (demand.param$nDemog > 0) {
      if (!("demogMean" %in% names(demand.param))) {
        demand.param$demogMean <- rep(0, demand.param$nDemog)
        message("demogMean not provided. Defaulting to 0 (demeaned demographic).")
      }
      if (!("demogCov" %in% names(demand.param))) {
        demand.param$demogCov <- diag(demand.param$nDemog)
        warning(
          "demogCov not provided. Defaulting to identity matrix (unit variance, independent). ",
          "Consider specifying demogCov based on your data's variance."
        )
      }
    }
    if ("demogMean" %in% names(demand.param) &&
      length(demand.param$demogMean) != demand.param$nDemog) {
      stop(
        "demogMean length (", length(demand.param$demogMean),
        ") does not match piDemog length (", demand.param$nDemog, "."
      )
    }
    if ("demogCov" %in% names(demand.param)) {
      if (!is.matrix(demand.param$demogCov) ||
        nrow(demand.param$demogCov) != demand.param$nDemog ||
        ncol(demand.param$demogCov) != demand.param$nDemog) {
        stop("demogCov must be a square matrix with dimensions equal to piDemog length.")
      }
    }
    if (!("sigmaNest" %in% names(demand.param))) {
      demand.param$sigmaNest <- 1
      message("'sigmaNest' not provided for BLP. Defaulting to 1 (flat logit).")
    }
    if (!is.numeric(demand.param$sigmaNest) || length(demand.param$sigmaNest) != 1 ||
      is.na(demand.param$sigmaNest) || !is.finite(demand.param$sigmaNest) ||
      demand.param$sigmaNest <= 0 || demand.param$sigmaNest > 1) {
      stop("'sigmaNest' (nesting parameter) must be a single numeric value in (0,1].")
    }
    if (!is.numeric(demand.param$nDraws) || length(demand.param$nDraws) != 1 ||
      !is.finite(demand.param$nDraws) || demand.param$nDraws < 1) {
      stop("'demand.param$nDraws' must be a positive scalar.")
    }
    if ("prodChar" %in% names(demand.param)) {
      if (!is.matrix(demand.param$prodChar) || nrow(demand.param$prodChar) != nprods) {
        stop("'prodChar' must be a k x L matrix where k is the number of products.")
      }
      nChar <- ncol(demand.param$prodChar)
      if (!("beta" %in% names(demand.param)) || length(demand.param$beta) != nChar) {
        stop("'beta' must have length equal to number of characteristics in 'prodChar'.")
      }
      if ("sigmaChar" %in% names(demand.param) && length(demand.param$sigmaChar) != nChar) {
        stop("'sigmaChar' must have length equal to number of characteristics.")
      }
      if ("pi" %in% names(demand.param)) {
        if (demand.param$nDemog == 0) {
          warning("'pi' provided but 'nDemog' is 0. Ignoring 'pi'.")
          demand.param$pi <- NULL
        } else if (!is.matrix(demand.param$pi) ||
          nrow(demand.param$pi) != demand.param$nDemog ||
          ncol(demand.param$pi) != nChar) {
          stop("'pi' must be a nDemog x L matrix where L is the number of characteristics.")
        }
      }
    }

    if ("meanval" %in% names(demand.param)) {
      if (all(demand.param$meanval != 0)) {
        normIndex <- NA_integer_
        if (!sharesProvided) {
          shares <- rep(1 / (nprods + 1), nprods)
        }
      } else {
        normIndex <- which(demand.param$meanval == 0)[1]
      }
    } else {
      ## When mean utilities are recovered from observed shares, retain the
      ## no-outside-good normalization when the supplied shares exhaust the
      ## market.  The BLP contraction uses the same normalization as
      ## calcShares() below; forcing NA here would make a sum-one market
      ## impossible to match because the fixed point would still include an
      ## outside option.
      normIndex <- if (isTRUE(all.equal(sum(shares), 1,
                                        check.names = FALSE))) {
        1L
      } else {
        NA_integer_
      }
    }

    alphaVal <- if ("alpha" %in% names(demand.param)) {
      demand.param$alpha
    } else if ("alphaMean" %in% names(demand.param)) {
      demand.param$alphaMean
    } else {
      demand.param$alpha_mean
    }
    if (!is.numeric(alphaVal) || length(alphaVal) != 1 || is.na(alphaVal) || !is.finite(alphaVal)) {
      stop("'demand.param' must include a scalar 'alpha' (or 'alphaMean'/'alpha_mean').")
    }
    demand.param$alpha <- alphaVal
    outputFlag <- alphaVal < 0
    shareInside <- sum(shares)
    if (missing(priceOutside)) {
      priceOutside <- 0
    }
    if (marginsProvided) {
      warning("'margins' supplied to 'sim()' are not used for BLP calibration; marginal costs are recovered from observed prices and the demand system.")
    }
  } else if (demand %in% c("Logit", "LogitNests")) {
    if (!("meanval" %in% names(demand.param))) {
      stop("'demand.param' does not contain 'meanval'.")
    }
    if (length(demand.param$meanval) != nprods || any(is.na(demand.param$meanval))) {
      stop("'meanval' must be a length-k vector of product mean valuations. NAs not allowed.")
    }
    if ("normIndex" %in% names(demand.param)) {
      normIndex <- demand.param$normIndex
      demand.param$normIndex <- NULL
    } else if (all(demand.param$meanval != 0)) {
      normIndex <- NA_integer_
      if (!sharesProvided) {
        shares <- rep(1 / (nprods + 1), nprods)
      }
    } else {
      normIndex <- which(demand.param$meanval == 0)[1]
    }
    alphaVal <- if ("alpha" %in% names(demand.param)) {
      demand.param$alpha
    } else if ("alphaMean" %in% names(demand.param)) {
      demand.param$alphaMean
    } else {
      demand.param$alpha_mean
    }
    if (!is.numeric(alphaVal) || length(alphaVal) != 1 || is.na(alphaVal) || !is.finite(alphaVal)) {
      stop("'demand.param' must include a scalar 'alpha' (or 'alphaMean'/'alpha_mean').")
    }
    demand.param$alpha <- alphaVal
    outputFlag <- alphaVal < 0
    shareInside <- sum(shares)
    if (missing(priceOutside)) {
      priceOutside <- 0
    }
    if (demand == "LogitNests") {
      if (!("sigma" %in% names(demand.param))) {
        stop("'demand.param' does not contain 'sigma'.")
      }
      if (missing(nests) || length(nests) != nprods) {
        stop("When 'demand' equals 'LogitNests', 'nests' must equal a vector whose length equals the number of products.")
      }
      if (!is.numeric(demand.param$sigma) || any(!is.finite(demand.param$sigma)) ||
        any(demand.param$sigma <= 0) || any(demand.param$sigma > 1)) {
        stop("'demand.param$sigma' must contain numeric nesting parameters in (0,1].")
      }
      parmsStartSigma <- demand.param$sigma
      if (length(demand.param$sigma) == 1) {
        constraint <- TRUE
        demand.param$sigma <- rep(demand.param$sigma, nlevels(nests))
      } else {
        constraint <- FALSE
      }
      if (nlevels(nests) != length(demand.param$sigma)) {
        stop("The number of nests in 'nests' must either equal the number of nesting parameters in 'demand.param$sigma'.")
      }
    }
  } else if (demand %in% c("CES", "CESNests")) {
    if (!("meanval" %in% names(demand.param)) ||
      length(demand.param$meanval) != nprods ||
      any(is.na(demand.param$meanval))) {
      stop("'demand.param' must contain a length-k vector 'meanval' with no missing values.")
    }
    if (!("gamma" %in% names(demand.param)) || !is.numeric(demand.param$gamma) ||
      length(demand.param$gamma) != 1 ||
      is.na(demand.param$gamma) || !is.finite(demand.param$gamma)) {
      stop("'demand.param' must contain a scalar 'gamma'.")
    }
    outputFlag <- demand.param$gamma > 0
    if ("shareInside" %in% names(demand.param)) {
      shareInside <- demand.param$shareInside
      if (!is.numeric(shareInside) || length(shareInside) != 1 || is.na(shareInside) || !is.finite(shareInside) ||
        shareInside <= 0 || shareInside > 1) {
        stop("'demand.param$shareInside' must be a scalar in (0, 1].")
      }
      demand.param$shareInside <- NULL
      demand.param$alpha <- if (shareInside < 1) 1 / shareInside - 1 else NULL
    } else if ("alpha" %in% names(demand.param)) {
      if (!is.numeric(demand.param$alpha) || length(demand.param$alpha) != 1 || is.na(demand.param$alpha) ||
        !is.finite(demand.param$alpha) || demand.param$alpha <= -1) {
        stop("'demand.param$alpha' must be a scalar greater than -1.")
      }
      shareInside <- 1 / (1 + demand.param$alpha)
    } else {
      warning("'demand.param' does not contain either 'alpha' or 'shareInside'. Setting shareInside=1 and alpha=NULL.")
      shareInside <- 1
      demand.param$alpha <- NULL
    }
    normIndex <- if ("normIndex" %in% names(demand.param)) {
      index <- demand.param$normIndex
      demand.param$normIndex <- NULL
      index
    } else which(demand.param$meanval == 1)[1]
    if (is.na(normIndex)) {
      normIndex <- NA_integer_
      if (!sharesProvided) {
        shares <- rep(1 / (nprods + 1), nprods)
      }
    }
    if (missing(priceOutside)) {
      priceOutside <- 1
    }
    if (demand == "CESNests") {
      if (!("sigma" %in% names(demand.param))) {
        stop("'demand.param' does not contain 'sigma'.")
      }
      if (missing(nests) || length(nests) != nprods) {
        stop("When 'demand' equals 'CESNests', 'nests' must equal a vector whose length equals the number of products.")
      }
      if (!is.numeric(demand.param$sigma) || any(!is.finite(demand.param$sigma)) ||
          !isTRUE(demand.param$gamma > 1) ||
          any(demand.param$sigma <= demand.param$gamma)) {
        if (isTRUE(demand.param$gamma > 1)) {
          stop("'demand.param$sigma' must satisfy sigma_g > gamma > 1 for output-market CESNests.")
        }
        stop("'demand.param$sigma' and 'gamma' do not define a supported CESNests input-market model.")
      }
      parmsStartSigma <- demand.param$sigma
      if (length(demand.param$sigma) == 1) {
        constraint <- TRUE
        demand.param$sigma <- rep(demand.param$sigma, nlevels(nests))
      } else {
        constraint <- FALSE
      }
      if (nlevels(nests) != length(demand.param$sigma)) {
        stop("The number of nests in 'nests' must either equal the number of nesting parameters in 'demand.param$sigma'.")
      }
    }
  } else if (demand == "LogitCap") {
    if (missing(capacities)) {
      stop("'capacities' must be supplied when 'demand' equals 'LogitCap'.")
    }
    if (length(capacities) != nprods || any(!is.finite(capacities)) || any(capacities < 0)) {
      stop("'capacities' must be a non-negative length-k vector.")
    }
    alphaVal <- if ("alpha" %in% names(demand.param)) {
      demand.param$alpha
    } else if ("alphaMean" %in% names(demand.param)) {
      demand.param$alphaMean
    } else {
      demand.param$alpha_mean
    }
    if (!is.numeric(alphaVal) || length(alphaVal) != 1 || is.na(alphaVal) || !is.finite(alphaVal)) {
      stop("'demand.param' must include a scalar 'alpha' (or 'alphaMean'/'alpha_mean').")
    }
    demand.param$alpha <- alphaVal
    outputFlag <- alphaVal < 0
    if (!("meanval" %in% names(demand.param)) ||
      length(demand.param$meanval) != nprods ||
      any(!is.finite(demand.param$meanval))) {
      stop("For 'LogitCap' simulation, 'demand.param' must contain a finite length-k 'meanval' vector.")
    }
    if (!("mktSize" %in% names(demand.param))) {
      mktSize <- sum(capacities)
      warning("'demand.param' does not contain 'mktSize'. Setting 'mktSize' equal to the sum of 'capacities'.")
      demand.param$mktSize <- mktSize
    } else {
      mktSize <- demand.param$mktSize
    }
    if (length(mktSize) != 1 || !is.finite(mktSize) || mktSize <= 0) {
      stop("'demand.param$mktSize' must be a positive scalar.")
    }
    if (sum(capacities) > mktSize) {
      stop("'sum(capacities)' cannot exceed 'demand.param$mktSize'.")
    }
    if (missing(priceOutside)) {
      priceOutside <- 0
    }
    ## Capacities are constraints, not demand shares.  Recover the observed
    ## shares from the supplied structural Logit parameters at the supplied
    ## prices, then compare the implied quantities with capacity below.
    normIndex <- if (any(demand.param$meanval == 0)) {
      which(demand.param$meanval == 0)[1]
    } else {
      NA_integer_
    }
    eta <- demand.param$meanval + alphaVal * (prices - priceOutside)
    rawShares <- exp(eta)
    if (is.na(normIndex)) {
      shares <- rawShares / (1 + sum(rawShares))
    } else {
      shares <- rawShares / sum(rawShares)
    }
    shareInside <- sum(shares)
    insideSize <- mktSize * shareInside
    quantities <- mktSize * shares
    if (any(!is.finite(quantities))) {
      stop("'demand.param' implies non-finite quantities at the supplied prices.")
    }
    if (any(quantities > capacities + 1e-8)) {
      stop("'demand.param' implies quantities above capacity at the supplied prices.")
    }
    constrained <- abs(quantities - capacities) <= 1e-8
    if (any(constrained) && !marginsProvided) {
      stop("'margins' must be supplied for products that are at capacity in a LogitCap simulation.")
    }
    if (any(constrained & !is.finite(margins))) {
      stop("'margins' must be finite for products that are at capacity in a LogitCap simulation.")
    }
  }

 ## Checks for Linear-demand style models
  if (demand %in% c("Linear", "LogLin", "AIDS")) {
    if (!("slopes" %in% names(demand.param))) {
      stop("'demand.param' does not contain 'slopes'")
    }
    if (!("intercepts" %in% names(demand.param))) {
      stop("'demand.param' does not contain 'intercepts'")
    }

    if (!(is.matrix(demand.param$slopes)) ||
      ncol(demand.param$slopes) != nprods ||
      nrow(demand.param$slopes) != nprods ||
      any(diag(demand.param$slopes) > 0)) {
      stop("'slopes' must be a k x k matrix of slope coeficients whose diagonal elements must all be negative.")
    }
    if (!is.vector(demand.param$intercepts) ||
      length(demand.param$intercepts) != nprods ||
      isTRUE(any(demand.param$intercepts < 0, na.rm = TRUE))) {
      stop("'intercepts' must be a length-k vector whose elements are all non-negative")
    }

    if (demand == "AIDS" &&
      !("mktElast" %in% names(demand.param))) {
      warning("'demand.param' does not contain 'mktElast'. Setting 'mktElast' equal to -1")
      demand.param$mktElast <- -1
    }
  }

  if (!is.null(output)) outputFlag <- output


  ## Create constructors for each demand system specified in the 'demand' parameter

  if (demand == "CESNests") {
    result <- new(demand,
      prices = prices, shares = shares, margins = margins,
      weights = sim_weights,
      mcDelta = mcDelta,
      subset = subset,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      nests = nests,
      normIndex = normIndex,
      parmsStart = c(demand.param$gamma, parmsStartSigma),
      priceStart = priceStart,
      priceOutside = priceOutside,
      constraint = constraint,
      shareInside = shareInside, labels = labels
    )
  } else if (demand == "LogitNests") {
    result <- new(demand,
      prices = prices, shares = shares, margins = margins,
      output = outputFlag,
      weights = sim_weights,
      mcDelta = mcDelta,
      subset = subset,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      nests = nests,
      normIndex = normIndex,
      parmsStart = c(demand.param$alpha, parmsStartSigma),
      priceStart = priceStart,
      priceOutside = priceOutside,
      constraint = constraint,
      shareInside = shareInside, labels = labels
    )
  } else if (demand == "BLP") {
    # Determine class based on supply type
    if (supply == "cournot") {
      demandClass <- "CournotBLP"
    } else if (supply == "moncom") {
      demandClass <- "MonComBLP"
    } else {
      demandClass <- "LogitBLP"
    }

    result <- new(demandClass,
      prices = prices,
      shares = shares,
      margins = margins,
      weights = sim_weights,
      slopes = demand.param,
      normIndex = normIndex,
      mcDelta = mcDelta,
      insideSize = insideSize,
      subset = subset,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      priceStart = priceStart,
      priceOutside = priceOutside,
      shareInside = shareInside,
      output = outputFlag,
      nDraws = demand.param$nDraws,
      labels = labels
    )
  } else if (demand %in% c("Logit", "CES")) {
    result <- switch(supply,
      moncom = new(paste0("MonCom", demand),
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        mcDelta = mcDelta,
        insideSize = insideSize,
        subset = subset,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        priceStart = priceStart,
        priceOutside = priceOutside,
        shareInside = shareInside,
        output = outputFlag,
        labels = labels
      ),
      bertrand = new(demand,
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        mcDelta = mcDelta,
        insideSize = insideSize,
        subset = subset,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        priceStart = priceStart,
        priceOutside = priceOutside,
        shareInside = shareInside,
        output = outputFlag,
        labels = labels
      ),
      cournot = new(paste0(demand, "Cournot"),
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        mcDelta = mcDelta,
        insideSize = insideSize,
        subset = subset,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        priceStart = priceStart,
        priceOutside = priceOutside,
        shareInside = shareInside,
        output = outputFlag,
        labels = labels
      ),
      bargaining = new(paste0("Bargaining", demand),
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        bargpowerPre = bargpowerPre,
        bargpowerPost = bargpowerPost,
        insideSize = insideSize,
        mcDelta = mcDelta,
        subset = subset,
        priceOutside = priceOutside,
        shareInside = shareInside,
        priceStart = priceStart,
        output = outputFlag,
        labels = labels,
        cls = paste0("Bargaining", demand)
      ),
      auction2nd = new(paste0("Auction2nd", demand),
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        insideSize = insideSize,
        mcDelta = mcDelta,
        subset = subset,
        priceOutside = priceOutside,
        shareInside = shareInside,
        priceStart = priceStart,
        output = outputFlag,
        labels = labels,
        cls = paste0("Auction2nd", demand)
      ),
      bargaining2nd = new(paste0("Bargaining2nd", demand),
        prices = prices, shares = shares,
        margins = margins,
        weights = sim_weights,
        normIndex = normIndex,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        bargpowerPre = bargpowerPre,
        bargpowerPost = bargpowerPost,
        insideSize = insideSize,
        mcDelta = mcDelta,
        subset = subset,
        priceOutside = priceOutside,
        shareInside = shareInside,
        priceStart = priceStart,
        output = outputFlag,
        labels = labels,
        cls = paste0("Bargaining2nd", demand)
      )
    )
  } else if (demand == "LogitCap") {
    result <- new(demand,
      prices = prices, shares = shares,
      margins = margins,
      capacitiesPre = capacities,
      capacitiesPost = capacities,
      insideSize = insideSize,
      normIndex = normIndex,
      ownerPre = ownerPre,
      ownerPost = ownerPost,
      mcDelta = mcDelta,
      subset = subset,
      priceOutside = priceOutside,
      priceStart = priceStart, shareInside = sum(shares),
      output = outputFlag,
      labels = labels
    )
  } else if (demand == "Linear") {
    ## The Linear and LogLin classes validate diversion ratios while they are
    ## initialized, before sim() installs the user-supplied slope matrix.  Use
    ## the implied diversion matrix as the placeholder so valid parameterized
    ## simulations are not rejected by the class validator.  This is the same
    ## identity used by calcSlopes,Linear-method: D_ij = -B_ji / B_jj.
    sim_diversion <- if (is.null(diversions)) {
      -t(demand.param$slopes) /
        matrix(diag(demand.param$slopes), nrow = nprods, ncol = nprods, byrow = TRUE)
    } else {
      diversions
    }
    result <- new(demand,
      prices = prices, quantities = shares, margins = margins,
      shares = shares, mcDelta = mcDelta, subset = subset,
      ownerPre = ownerPre, diversion = sim_diversion,
      symmetry = identical(demand.param$slopes, t(demand.param$slopes)),
      ownerPost = ownerPost, priceStart = priceStart, output = outputFlag,
      labels = labels
    )
  } else if (demand == "AIDS") {
    ## find the market elasticity that best explains user-supplied intercepts and prices

    aidsShares <- as.vector(demand.param$intercepts + demand.param$slopes %*% log(prices)) # AIDS needs actual shares for prediction
    aidsDiv <- tcrossprod(1 / (1 - aidsShares), aidsShares)
    diag(aidsDiv) <- -1

    result <- new(demand,
      prices = prices, quantities = shares, margins = margins,
      shares = aidsShares,
      mcDelta = mcDelta, subset = subset, mktElast = demand.param$mktElast,
      ownerPre = ownerPre, diversion = aidsDiv,
      priceStart = priceStart,
      ownerPost = ownerPost, labels = labels
    )
  } else if (demand == "LogLin") {
    sim_diversion <- if (is.null(diversions)) {
      -t(demand.param$slopes) /
        matrix(diag(demand.param$slopes), nrow = nprods, ncol = nprods, byrow = TRUE)
    } else {
      diversions
    }
    result <- new(demand,
      prices = prices, quantities = shares, margins = margins,
      shares = shares, mcDelta = mcDelta, subset = subset, priceStart = priceStart,
      ownerPre = ownerPre, diversion = sim_diversion,
      ownerPost = ownerPost, output = outputFlag, labels = labels
    )
  }


  if (demand %in% c("Linear", "LogLin", "AIDS")) {
    result@slopes <- demand.param$slopes
    result@intercepts <- demand.param$intercepts
  } else {
    result@slopes <- demand.param
  }

  ## Convert ownership vectors to ownership matrices before any calibration step
  result@ownerPre <- ownerToMatrix(result, TRUE)
  result@ownerPost <- ownerToMatrix(result, FALSE)
  if (!is.null(revenueRetentionPre) || !is.null(revenueRetentionPost)) {
    result <- setRetention(result, revenueRetentionPre, revenueRetentionPost)
  }

  ## Recover any implied demand parameters needed before MC calibration.
  ## LogitCap simulations already received structural alpha/meanval above;
  ## recalibrating them from capacity-bound margins makes alpha unidentified
  ## and silently discards the user's demand parameters.
  if (demand == "BLP") {
    result <- calcSlopes(result)
  }

  ## Use observed prices as the pre-merger equilibrium throughout calibration
  result@pricePre <- prices

  ## Calibrate marginal costs from observed prices and demand params
  if (demand == "LogitCap") {
    result@mktSize <- mktSize
  }
  result@mcPre <- calcMC(result, TRUE)
  result@mcPost <- calcMC(result, FALSE)

  if (demand == "AIDS") {
    ## Solve Non-Linear System for Price Changes
    result@priceDelta <- calcPriceDelta(result, ...)
  }

  ## Use observed prices as pre-merger equilibrium.  Direct sim() retains
  ## the historical solve default; specify(baseline = "observed") defers
  ## this first nonlinear solve to the counterfactual target.
  if (!is.logical(solve_equilibrium) || length(solve_equilibrium) != 1L ||
      is.na(solve_equilibrium)) {
    stop("'solve_equilibrium' must be a single logical value")
  }
  if (isTRUE(solve_equilibrium)) {
    if (!supply %in% c("auction2nd", "bargaining2nd")) {
      result@pricePost <- calcPrices(result, FALSE, subset = subset, ...)
    } else {
      result@pricePost <- calcPrices(result, FALSE, ...)
    }
  } else {
    names(result@pricePre) <- result@labels
    result@pricePost <- result@pricePre
  }

  if (any(grepl("logit", demand, ignore.case = TRUE), na.rm = TRUE)) {
    result@mktSize <- insideSize / sum(calcShares(result))
  } else if (any(grepl("ces", demand, ignore.case = TRUE), na.rm = TRUE)) {
    alpha <- result@slopes$alpha
    result@mktSize <- if (length(alpha) == 1 && is.finite(alpha)) {
      insideSize * (1 + alpha)
    } else {
      insideSize
    }
  }


  return(result)
}


#' @rdname Sim-Functions
#' @export
sim <- function(prices,
                shares = NULL,
                margins = NULL,
                supply = c("bertrand", "moncom", "cournot", "auction2nd", "bargaining", "bargaining2nd"),
                demand = c("Linear", "AIDS", "LogLin", "Logit", "CES", "LogitNests", "CESNests", "LogitCap", "BLP", "LogitBLP", "CournotBLP"),
                demand.param,
                ownerPre, ownerPost, nests, capacities,
                mcDelta = rep(0, length(prices)),
                subset = rep(TRUE, length(prices)),
                insideSize = 1,
                priceOutside,
                priceStart,
                bargpowerPre = rep(0.5, length(prices)),
                bargpowerPost = bargpowerPre,
                labels = paste("Prod", 1:length(prices), sep = ""),
                price_domain = NULL,
                ...) {
    if (!is.null(price_domain)) price_domain <- match.arg(price_domain, c("positive", "real"))
    demand_name <- match.arg(demand)
    supply_missing <- missing(supply)
    supply_name <- match.arg(supply)

    ## Preserve the historical BLP aliases.  `CournotBLP` means BLP demand
    ## with Cournot conduct when supply is omitted, while `LogitBLP` means
    ## BLP demand with Bertrand conduct.  Incompatible explicit conduct must
    ## continue through the legacy path so it retains the old error message.
    registry_demand <- demand_name
    alias_compatible <- TRUE
    if (identical(demand_name, "LogitBLP")) {
        alias_compatible <- identical(supply_name, "bertrand")
        registry_demand <- "BLP"
    } else if (identical(demand_name, "CournotBLP")) {
        alias_compatible <- supply_missing || identical(supply_name, "cournot")
        if (supply_missing) supply_name <- "cournot"
        registry_demand <- "BLP"
    }

    normalized_spec <- try(
        model_spec(.normalize_demand_name(registry_demand),
                   .normalize_conduct_name(supply_name)),
        silent = TRUE
    )
    migrated <- alias_compatible && !inherits(normalized_spec, "try-error") &&
        .model_registry_supports(normalized_spec, "specify") &&
        .model_registry_supports(normalized_spec, "simulate")
    if (migrated) {
        dots <- list(...)
        ## Preserve the historical sim() default for BLP parameter-loading
        ## calls.  The refactor API uses integration = "auto" (GH for the
        ## one-dimensional price-only case), but legacy sim() used fixed-draw
        ## Monte Carlo with 1,000 draws unless callers supplied a rule/draws.
        ## This default is only appropriate for the price-only case that
        ## specify() itself would route to .specify_blp_conduct_fit(); the
        ## demographic/characteristic/nested case has its own, better
        ## defaults (e.g. Gauss-Hermite for a single demographic dimension)
        ## that this historical override must not clobber.
        if (identical(registry_demand, "BLP") &&
            .blp_price_only_parameters(demand.param) &&
            is.null(dots$integration) && is.null(dots$nNodes) &&
            is.null(dots$integrationPoints) &&
            is.null(dots$draws) && is.null(dots$consDraws) &&
            is.null(demand.param$integration) &&
            is.null(demand.param$nNodes) &&
            is.null(demand.param$integrationPoints) &&
            is.null(demand.param$draws) &&
            is.null(demand.param$consDraws)) {
            dots$integration <- "monte-carlo"
            if (is.null(dots$nDraws) && is.null(demand.param$nDraws)) {
                dots$nDraws <- 5000L
            }
        }
        specify_args <- list(
            demand = registry_demand,
            conduct = supply_name,
            prices = prices,
            parameters = demand.param,
            ownerPre = ownerPre,
            shares = shares,
            margins = margins,
            quantities = if (demand_name %in% c("Linear", "LogLin")) {
                if (is.null(shares)) rep(1 / length(prices), length(prices)) else shares
            } else {
                NULL
            },
            insideSize = insideSize,
            labels = labels
        )
        if (identical(registry_demand, "BLP") && is.null(dots$output)) {
            legacy_alpha <- demand.param$alphaMean
            if (is.null(legacy_alpha)) legacy_alpha <- demand.param$alpha
            if (is.null(legacy_alpha)) legacy_alpha <- demand.param$alpha_mean
            if (is.numeric(legacy_alpha) && length(legacy_alpha) == 1L &&
                is.finite(legacy_alpha)) specify_args$output <- legacy_alpha < 0
        }
        if (!missing(nests)) specify_args$nests <- nests
        if (!missing(capacities)) specify_args$capacities <- capacities
        if (!missing(priceOutside)) specify_args$priceOutside <- priceOutside
        if (!missing(priceStart)) specify_args$priceStart <- priceStart
        if (supply_name %in% c("bargaining", "bargaining2nd")) {
            specify_args$bargpowerPre <- bargpowerPre
            specify_args$bargpowerPost <- bargpowerPost
        }
        fit <- do.call(specify, c(specify_args, dots))
        ## The parameterized construction path captures informational BLP
        ## messages so that `specify()` remains quiet and diagnostics retain
        ## them.  Re-emit them here for legacy `sim()` callers, whose public
        ## output historically included these messages.
        if (length(fit@diagnostics$messages)) {
            for (message_text in fit@diagnostics$messages) {
                message(message_text)
            }
        }
        simulate_args <- list(
            object = fit,
            ownerPost = ownerPost,
            mcDelta = mcDelta,
            subset = subset,
            price_domain = price_domain
        )
        if (supply_name %in% c("bargaining", "bargaining2nd")) {
            simulate_args$bargpowerPost <- bargpowerPost
        }
        return(do.call(simulate, c(simulate_args, dots)))
    }

    if (identical(price_domain, "real")) {
        stop("price_domain = 'real' is unavailable for this sim() demand/conduct combination.")
    }
    legacy_args <- list(
        prices = prices,
        shares = shares,
        margins = margins,
        supply = supply,
        demand = demand,
        demand.param = demand.param,
        ownerPre = ownerPre,
        ownerPost = ownerPost,
        mcDelta = mcDelta,
        subset = subset,
        insideSize = insideSize,
        bargpowerPre = bargpowerPre,
        bargpowerPost = bargpowerPost,
        labels = labels
    )
    if (!missing(nests)) legacy_args$nests <- nests
    if (!missing(capacities)) legacy_args$capacities <- capacities
    if (!missing(priceOutside)) legacy_args$priceOutside <- priceOutside
    if (!missing(priceStart)) legacy_args$priceStart <- priceStart
    do.call(.sim_legacy, c(legacy_args, list(...)))
}
