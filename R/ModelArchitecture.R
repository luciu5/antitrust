#' A shared structural fit contract
#'
#' A fitted structural model records the assumptions and observations used
#' to recover its parameters. This virtual class defines the slots shared
#' by antitrust and its extensions. A concrete subclass supplies the
#' economic methods for simulating a change or translating the fit to
#' another model.
#' @slot spec A normalized structural model specification.
#' @slot model The fitted model state.
#' @slot parameters Structural parameters recovered by calibration or supplied
#'   directly by the caller.
#' @slot observed The observed pre-merger inputs.
#' @slot diagnostics Calibration, construction, and dispatch metadata.
#' @export
#' @exportClass StructuralFit
setClass(
    Class = "StructuralFit",
    representation = representation(
        spec = "ANY",
        model = "ANY",
        parameters = "list",
        observed = "list",
        diagnostics = "list"
    ),
    prototype = prototype(
        spec = list(),
        parameters = list(),
        observed = list(),
        diagnostics = list()
    ),
    contains = "VIRTUAL"
)

#' Initialize a fitted model's observed baseline state
#'
#' When structural parameters are supplied, the usual baseline is the
#' equilibrium obtained by solving the model. Supported flat Logit and CES
#' specifications can instead take observed prices as the baseline after
#' validating prices and costs. The method records which choice was made.
#' An extension can implement the same operation for a market with
#' additional policy information, such as tariffs.
#' @param object A fitted \code{StructuralFit} object.
#' @param baseline Either \code{"solve"} or \code{"observed"}.
#' @return The fitted object with baseline lifecycle diagnostics updated.
#' @export
setGeneric(
    "initialize_baseline_state",
    function(object, baseline = c("solve", "observed")) {
        standardGeneric("initialize_baseline_state")
    }
)

#' @rdname initialize_baseline_state
#' @export
setMethod(
    "initialize_baseline_state", "StructuralFit",
    function(object, baseline = c("solve", "observed")) {
        stop("no initialize_baseline_state() method is defined for objects of class '",
             class(object)[[1]], "'.")
    }
)


#' A calibrated structural model
#'
#' An \code{AntitrustFit} keeps the demand and conduct assumptions, observed
#' market and structural parameters together so that several proposals can
#' be evaluated from the same starting point. Pass the fit directly to
#' baseline methods such as \code{\link{calcMC}} and \code{\link{diversion}}.
#' Use \code{coef(fit)} to retrieve its stored structural parameters.
#' For price changes and welfare comparisons, pass the proposal to
#' \code{\link{simulate}} and apply the result methods to the solved market.
#' @slot spec An \code{antitrust_model_spec} object.
#' @slot model The calibrated existing S4 model state.
#' @slot parameters Structural parameters recovered by calibration.
#' @slot observed The observed pre-merger inputs.
#' @slot diagnostics Calibration warnings, messages, and dispatch metadata.
#' @export
#' @exportClass AntitrustFit
setClass(
    Class = "AntitrustFit",
    contains = "StructuralFit",
    prototype = prototype(
        spec = list(),
        parameters = list(),
        observed = list(),
        diagnostics = list()
    )
)

#' @rdname AntitrustFit-class
#' @param object An \code{AntitrustFit}.
#' @param ... Reserved for the \code{coef()} generic.
#' @return \code{coef()} returns the stored list of structural parameters,
#'   with the elements and dimensions used by this demand and conduct model.
#' @importFrom stats coef
#' @export
coef.AntitrustFit <- function(object, ...) {
    object@parameters
}

#' @rdname initialize_baseline_state
#' @export
setMethod(
    "initialize_baseline_state", "AntitrustFit",
    function(object, baseline = c("solve", "observed")) {
        baseline <- match.arg(baseline)
        if (identical(baseline, "observed")) {
            spec <- object@spec
            if (!inherits(spec, "antitrust_model_spec") ||
                !identical(spec$variant, "standard") ||
                !spec$demand %in% c("logit", "ces")) {
                stop("baseline = 'observed' is supported only for standard supplied-parameter Logit/CES models.")
            }
            prices <- object@observed$prices
            model <- object@model
            if (is.null(prices) || length(prices) != length(model@pricePre) ||
                any(!is.finite(prices)) ||
                !isTRUE(all.equal(as.numeric(model@pricePre), as.numeric(prices),
                                  check.attributes = FALSE))) {
                stop("baseline = 'observed' requires the model's pre-merger prices to equal the supplied observed prices.")
            }
            if (!isTRUE(all.equal(as.numeric(model@pricePost), as.numeric(prices),
                                  check.attributes = FALSE))) {
                stop("baseline = 'observed' requires an observed post-price placeholder.")
            }
            if (length(model@mcPre) != length(prices) ||
                length(model@mcPost) != length(prices) ||
                any(!is.finite(model@mcPre)) || any(!is.finite(model@mcPost))) {
                stop("baseline = 'observed' requires initialized finite marginal-cost state.")
            }
            if ("ownerPre" %in% methods::slotNames(model) &&
                "ownerPost" %in% methods::slotNames(model) &&
                !isTRUE(all.equal(model@ownerPre, model@ownerPost,
                                  check.attributes = FALSE))) {
                stop("baseline = 'observed' requires neutral pre/post ownership state.")
            }
            if ("mcDelta" %in% methods::slotNames(model) &&
                (any(!is.finite(model@mcDelta)) || any(model@mcDelta != 0))) {
                stop("baseline = 'observed' requires a neutral cost-shock state.")
            }
            if ("subset" %in% methods::slotNames(model) &&
                (length(model@subset) != length(prices) ||
                 !is.logical(model@subset) || anyNA(model@subset) ||
                 any(!model@subset))) {
                stop("baseline = 'observed' requires all products active in the baseline.")
            }
            if (!isTRUE(all.equal(as.numeric(model@mcPre),
                                  as.numeric(model@mcPost),
                                  check.attributes = FALSE))) {
                stop("baseline = 'observed' requires equal pre/post marginal costs.")
            }
            cost_state <- attr(model, "antitrust_cost_state", exact = TRUE)
            if (is.list(cost_state) && !is.null(cost_state$base) &&
                !isTRUE(all.equal(as.numeric(cost_state$base),
                                  as.numeric(model@mcPre),
                                  check.attributes = FALSE))) {
                stop("baseline = 'observed' requires cost state to match pre-merger marginal costs.")
            }
        }
        object@diagnostics$baseline <- baseline
        object@diagnostics$baseline_equilibrium <- if (identical(baseline, "observed")) {
            "supplied_observed"
        } else {
            "legacy_solved"
        }
        object
    }
)

#' Validate a counterfactual against a fitted model
#'
#' @param object A fitted structural model.
#' @param counterfactual A \code{Counterfactual} object.
#' @return The validated counterfactual, invisibly.
#' @export
setGeneric(
    "validate_counterfactual",
    function(object, counterfactual) standardGeneric("validate_counterfactual")
)

#' @rdname validate_counterfactual
#' @export
setMethod(
    "validate_counterfactual", "AntitrustFit",
    function(object, counterfactual) {
        .validate_counterfactual_spec(counterfactual, object@spec)
    }
)

#' @rdname validate_counterfactual
#' @export
setMethod(
    "validate_counterfactual", "StructuralFit",
    function(object, counterfactual) {
        stop("no validate_counterfactual() method is defined for objects of class '",
             class(object)[[1]], "'.")
    }
)


#' Calibrate a structural antitrust model
#'
#' Fit the market before the proposed merger. The observations supply evidence
#' about demand and costs, and the assumed conduct determines how to use
#' that evidence. For example, a margin on one of a firm's products reflects
#' the sales that a price increase diverts to its other products. Supply
#' baseline ownership here so the calibration can account for those sales.
#' Use the returned fit in \code{\link{simulate}} to compare proposed mergers
#' or cost savings under the same estimated demand.
#' @param demand A demand-system name or an object returned by
#'   \code{\link{model_spec}}.
#' @param conduct A conduct name.  Omit it when \code{demand} is a model
#'   specification object.
#' @param prices A length-k vector of observed prices. Supply
#'   \code{prices = NA_real_} of the corresponding length for a
#'   shares-only AIDS route that accepts missing prices.
#' @param shares Length-k observed quantity shares for Logit and BLP,
#'   and revenue shares for CES and AIDS/PCAIDS. Standard models with an
#'   outside option retain it in the denominator. ALM models take
#'   inside-normalized shares.
#' @param margins Observed proportional margins in most routes. Use
#'   a plant-by-product matrix in general Cournot/Stackelberg.
#'   Second-score Logit uses conditional level margins; BLP and
#'   second-score CES use proportional margins. For routes that accept
#'   missing observations, use \code{NA}. Check the family help for
#'   moment counts and supply-specific requirements.
#' @param ownerPre Pre-merger ownership vector or matrix.
#' @param quantities A length-k vector of observed product quantities for
#'   Linear or LogLin calibration, or an n-by-k plant-quantity matrix for
#'   general Cournot/Stackelberg calibration.
#' @param variant A model-specific calibration variant. Defaults to
#'   \code{"standard"}. Use \code{"alm"} where implemented to infer
#'   outside share. Second-score auctions use the conduct identifier
#'   \code{"auction2nd"}.
#' @param knownElast A known own-price elasticity for PCAIDS calibration.
#' @param mktElast Market own-price elasticity for plain or nested PCAIDS.
#'   Omitting it assumes unit elasticity (-1) and issues a warning.
#' @param s0 A known outside-good share for price-only BLP calibration. It
#'   must lie in \code{[0, 1)} and product shares must sum to \code{1 - s0}.
#' @param revenueRetentionPre Optional positive seller revenue-retention vector
#'   at the observed baseline; values above one represent subsidies.
#' @param ... Model-specific baseline inputs and controls. Examples
#'   include \code{insideSize} (baseline inside quantity for Logit/BLP
#'   and inside expenditure for CES/AIDS), \code{diversions}, \code{nests},
#'   \code{capacitiesPre}, \code{bargpowerPre}, and optimizer controls.
#'   For BLP price-only calibration, pass \code{integration}, \code{nNodes},
#'   or fixed draws and weights as described in \code{\link{calcBLPintegration}}.
#'   The flat contraction uses \code{contractionTol = 1e-10} and
#'   \code{contractionMaxIter = 2000L} by default. For BLP calibration,
#'   \code{multistart = "adaptive"}
#'   evaluates a deterministic pilot and escalates to the retained grid when
#'   convergence diagnostics are inconclusive;
#'   \code{multistart = "exhaustive"} evaluates all 12 retained starts.
#' @return An \code{\linkS4class{AntitrustFit}} object.
#' @details Choose a model with \code{\link{supportedModels}}. Its
#'   \code{calibrator} column identifies the constructor or calibration
#'   method, and the model-family links explain which observations it needs.
#'   A proposed change in ownership or costs belongs in a
#'   \code{\link{counterfactual}}. Some direct capacity and bargaining
#'   constructors also accept equal pre- and post-merger settings for a
#'   baseline fit.
#'
#'   For price-only BLP, a candidate distribution of price coefficients
#'   determines the mean utilities that reproduce observed shares. The fit
#'   compares the resulting model margins with at least two informative
#'   proportional margins to recover the location and dispersion of price
#'   sensitivity. Use \code{\link{profileBLP}} to see how well those
#'   margins distinguish different dispersions. If demographic or
#'   characteristic heterogeneity is known, supply it through
#'   \code{\link{specify}}.
#' @seealso See \dQuote{Calibration fit and diversion} in \code{vignette("Workflow", package = "antitrust")}.
#' \code{\link{beer}}, \code{\link{supportedModels}}, \code{\link{simulate}},
#'   \code{\link{update.AntitrustFit}}, \code{\link{respecify}},
#'   \code{\link{calcDiagnostics}}
#' @examples
#' fit <- with(beer, calibrate("logit", "bertrand", prices = prices,
#'   shares = shares, margins = margins, ownerPre = ownerPre, labels = product))
#' # A common price coefficient need not reproduce every supplied margin.
#' cbind(supplied = beer$margins, fitted = calcMargins(fit))
#' @export
calibrate <- function(demand, conduct = NULL, prices, shares = NULL,
                      margins = NULL,
                      ownerPre, quantities = NULL, variant = "standard",
                      knownElast = NULL, mktElast = NULL, s0 = NULL,
                      revenueRetentionPre = NULL, ...) {
    spec <- .architecture_model_spec(demand, conduct, variant)

    entry <- .model_registry_entry(spec$demand, spec$conduct, spec$variant)
    if (!.model_registry_supports(spec, "calibrate")) {
        stop("calibrate() currently supports the registered standard and ALM model variants, including PCAIDS; unsupported structural models retain their legacy constructors.")
    }

    dots <- list(...)
    ## Keep a canonical baseline call so update() can genuinely rerun the
    ## target model's calibration equations.  The legacy constructor later
    ## receives placeholder post-merger state, but that implementation detail
    ## must not become part of the stored observed-data call.
    calibration_args <- c(
        list(demand = spec$demand, conduct = spec$conduct,
             prices = prices, shares = shares, margins = margins,
             ownerPre = ownerPre, quantities = quantities,
             variant = spec$variant, knownElast = knownElast,
             mktElast = mktElast, s0 = s0,
             revenueRetentionPre = revenueRetentionPre),
        dots
    )
    forbidden <- intersect(names(dots), c(
        "ownerPost", "mcDelta", "subset", "pricePost", "mcPre", "mcPost",
        "reservePost", "isLeaderPost", "productsPost", "mcfunPost",
        "vcfunPost", "dmcfunPost", "bargpowerPost", "capacitiesPost"
    ))
    ## LogitCap requires a post-capacity slot even at calibration time to
    ## satisfy the legacy class contract; it is a structural input there.
    if (identical(spec$demand, "logit_cap")) {
        forbidden <- setdiff(forbidden, "capacitiesPost")
    }
    if (spec$conduct %in% c("bargaining", "bargaining2nd")) {
        ## Legacy bargaining constructors require a post bargaining-power
        ## vector as part of their object contract; simulate() may replace it.
        forbidden <- setdiff(forbidden, "bargpowerPost")
    }
    if (length(forbidden)) {
        stop("'", forbidden[[1]], "' is a simulation scenario; supply it to simulate().")
    }
    if (identical(spec$conduct, "stackelberg")) {
        stack_post <- intersect(names(dots), c("productsPost", "mcfunPost",
                                               "vcfunPost", "dmcfunPost",
                                               "capacitiesPost"))
        if (length(stack_post)) {
            stop("'", stack_post[[1]], "' is a Stackelberg simulation scenario; supply it to simulate().")
        }
    }
    ## These formals are explicit for PCAIDS, but were historically passed
    ## through `...` for other demand systems.  Preserve that forwarding
    ## behavior for existing calibrate() callers.
    if (!is.null(knownElast) &&
        !spec$demand %in% c("pcaids", "pcaids_nests")) {
        dots$knownElast <- knownElast
    }
    if (!is.null(mktElast) &&
        !spec$demand %in% c("pcaids", "pcaids_nests")) {
        dots$mktElast <- mktElast
    }

    if (spec$demand %in% c("pcaids", "pcaids_nests") && is.null(mktElast)) {
        warning("Assuming 'mktElast = -1' for PCAIDS. Supply the market elasticity explicitly to confirm or change it.",
                call. = FALSE)
        mktElast <- -1
    }
    observed_extra <- list()

    if (spec$demand %in% c("linear", "loglin") &&
        identical(spec$conduct, "bertrand")) {
        if (is.null(quantities)) {
            stop("'quantities' must be supplied when calibrating Linear or LogLin demand.")
        }
        constructor_args <- list(
            prices = prices,
            quantities = quantities,
            margins = margins,
            ownerPre = ownerPre,
            ## The legacy constructors require both ownership states.
            ## Calibration uses pre-merger ownership for this placeholder;
            ## simulate() replaces it for the counterfactual.
            ownerPost = ownerPre
        )
    } else if (spec$demand == "pcaids") {
        if (is.null(knownElast)) {
            stop("'knownElast' must be supplied when calibrating PCAIDS demand.")
        }
        constructor_args <- list(
            shares = shares,
            knownElast = knownElast,
            mktElast = mktElast,
            prices = prices,
            ownerPre = ownerPre,
            ## PCAIDS requires both ownership states even though the legacy
            ## constructor performs its own price-change calculation.
            ownerPost = ownerPre
        )
    } else if (spec$demand == "pcaids_nests") {
        if (is.null(knownElast)) {
            stop("'knownElast' must be supplied when calibrating nested PCAIDS demand.")
        }
        if (is.null(margins)) {
            stop("'margins' must be supplied when calibrating nested PCAIDS demand.")
        }
        if (is.null(dots$nests)) {
            stop("'nests' must be supplied when calibrating nested PCAIDS demand.")
        }
        constructor_args <- list(
            shares = shares,
            margins = margins,
            knownElast = knownElast,
            mktElast = mktElast,
            prices = prices,
            ownerPre = ownerPre,
            ## PCAIDS requires both ownership states even though the legacy
            ## constructor performs its own price-change calculation.
            ownerPost = ownerPre
        )
    } else if (spec$demand == "auction2nd_cap") {
        if (is.null(dots$capacities)) {
            stop("'capacities' must be supplied when calibrating the capacity-constrained auction model.")
        }
        if (is.null(margins)) {
            stop("'margins' must be supplied when calibrating the capacity-constrained auction model.")
        }
        capacities <- dots$capacities
        dots$capacities <- NULL
        constructor_args <- list(
            capacities = capacities,
            margins = margins,
            prices = prices,
            ownerPre = ownerPre,
            ## The auction constructor requires both ownership states;
            ## simulate() replaces this placeholder for the scenario.
            ownerPost = ownerPre
        )
        observed_extra <- list(capacities = capacities)
    } else if (spec$conduct %in% c("cournot", "stackelberg") &&
               spec$demand %in% c("linear", "loglin")) {
        if (is.null(quantities)) {
            stop("'quantities' must be supplied when calibrating a Cournot model.")
        }
        constructor_args <- list(
            prices = prices,
            quantities = quantities,
            margins = margins,
            ownerPre = ownerPre,
            ## The legacy constructor requires both ownership states;
            ## simulate() replaces this placeholder for the scenario.
            ownerPost = ownerPre
        )
        if (spec$conduct == "stackelberg") {
            isLeaderPre <- dots$isLeaderPre
            dots$isLeaderPre <- NULL
            if (is.null(isLeaderPre)) {
                isLeaderPre <- matrix(FALSE, nrow = nrow(quantities),
                                      ncol = ncol(quantities))
            }
            constructor_args$isLeaderPre <- isLeaderPre
            ## Calibration uses the observed leader structure for the
            ## placeholder post-merger state; simulate() supplies the
            ## counterfactual leader structure.
            constructor_args$isLeaderPost <- isLeaderPre
            observed_extra <- list(isLeaderPre = isLeaderPre)
        }
        if (spec$demand == "loglin") {
            constructor_args$demand <- rep("log", length(prices))
        }
    } else {
        constructor_args <- list(
            prices = prices,
            shares = shares,
            margins = margins,
            ownerPre = ownerPre,
            ## The legacy constructors require both ownership states.
            ## Calibration uses pre-merger ownership for this placeholder;
            ## simulate() replaces it for the counterfactual.
            ownerPost = ownerPre
        )
    }
    if (identical(spec$demand, "blp")) {
        result <- .calibrate_blp_fit(
            spec = spec, prices = prices, shares = shares, margins = margins,
            ownerPre = ownerPre, s0 = s0, dots = dots,
            calibration_args = calibration_args,
            revenueRetentionPre = revenueRetentionPre
        )
        if (!is.null(revenueRetentionPre)) {
            result@model <- setRetention(result@model, revenueRetentionPre)
            result@model@mcPre <- calcMC(result@model, TRUE)
            result@model@mcPost <- calcMC(result@model, FALSE)
        }
        result@model <- .initialize_cost_state(result@model)
        result <- .retain_fit_metadata(result)
        return(result)
    }
    duplicate_core <- intersect(names(dots), names(constructor_args))
    if (length(duplicate_core)) {
        stop("argument(s) supplied more than once: ", paste(duplicate_core, collapse = ", "))
    }
    # These constructors use retained revenue in the observed margin equations.
    calibrates_retention <- entry$calibrator %in% c("logit", "ces")
    if (calibrates_retention) constructor_args$revenueRetentionPre <- revenueRetentionPre
    # Set this only on the constructor call. update() stores the observed inputs.
    if (isTRUE(entry$baseline_only)) constructor_args$.baseline_only <- TRUE
    constructor_args <- c(constructor_args, dots)

    captured <- .capture_architecture_conditions(
        do.call(.legacy_constructor(entry$calibrator), constructor_args)
    )
    model <- captured$value
    if (!is.null(revenueRetentionPre) && !calibrates_retention) {
        model <- setRetention(model, revenueRetentionPre)
        if (!methods::is(model, "Cournot")) {
            model@mcPre <- calcMC(model, TRUE)
            model@mcPost <- calcMC(model, FALSE)
        }
    }
    model <- .initialize_cost_state(model)
    solver <- if (spec$conduct %in% c("bertrand", "bargaining") &&
                  !is.null(dots$solver)) dots$solver else "nleqslv"

    fit <- new(
        "AntitrustFit",
        spec = spec,
        model = model,
        parameters = .model_parameters(model),
        observed = c(list(
            prices = prices,
            shares = shares,
            margins = margins,
            ownerPre = ownerPre
        ), observed_extra,
        if (!is.null(quantities)) list(quantities = quantities) else list(),
        if ("labels" %in% methods::slotNames(model)) {
            list(labels = model@labels)
        } else list(),
        if ("priceOutside" %in% methods::slotNames(model)) {
            list(priceOutside = model@priceOutside)
        } else list(),
        if ("priceStart" %in% methods::slotNames(model) &&
            length(model@priceStart)) {
            list(priceStart = model@priceStart)
        } else list(),
        if ("output" %in% methods::slotNames(model)) {
            list(output = model@output)
        } else list(),
        if ("insideSize" %in% methods::slotNames(model) &&
            length(model@insideSize)) {
            list(insideSize = model@insideSize)
        } else list()),
            diagnostics = c(list(
                status = "completed",
                model_class = class(model)[[1]],
                solver = solver,
                calibration_args = calibration_args,
                constrain.reserve = if (spec$demand == "auction2nd_cap" &&
                                    !is.null(dots[["constrain.reserve"]])) {
                dots[["constrain.reserve"]]
            } else {
                TRUE
            },
            warnings = captured$warnings,
                messages = captured$messages
        ), if (spec$conduct == "moncom") .moncom_diagnostics(model) else list())
    )
    .retain_fit_metadata(fit)
}


#' Construct a fitted structural model from supplied parameters
#'
#' Use demand parameters obtained elsewhere to simulate a change in this
#' market. For example, a price coefficient and mean product utilities
#' specify flat Logit demand. Baseline prices and ownership then determine
#' the marginal costs consistent with the assumed conduct. The returned fit
#' can be passed to \code{\link{simulate}} in the same way as a model fitted
#' from observations.
#' @param demand A demand-system name or an object returned by
#'   \code{\link{model_spec}}.
#' @param conduct A conduct name.  Omit it when \code{demand} is a model
#'   specification object.
#' @param variant Model variant, defaulting to \code{"standard"}. Use
#'   \code{\link{calibrate}} for registered ALM variants.
#' @param output Logical indicator for an output (\code{TRUE}) or input (\code{FALSE})
#'   market when the selected model supports both orientations.
#' @param baseline Baseline lifecycle: \code{"solve"} retains the legacy
#'   nonlinear solve, while \code{"observed"} binds supplied observed prices for
#'   standard flat Logit/CES models.
#' @param prices A length-k vector of observed product prices.
#' @param parameters A named list of structural demand parameters.
#'   For nested Logit and CES, supply an unnamed common \code{sigma}, a
#'   vector in order of first nest appearance, or a vector naming every
#'   nest exactly once. Named values are matched by label.
#' @param ownerPre Pre-merger ownership vector or matrix.
#' @param shares For BLP, observed quantity shares for mean-utility
#'   inversion when \code{parameters$meanval} is unavailable. Other
#'   routes generally derive shares from supplied primitives.
#' @param margins Optional baseline margins. Capacity models can
#'   require them for products exactly at capacity. See the family help.
#' @param quantities Observed quantities for Linear or LogLin demand.
#' @param insideSize Baseline inside quantity for Logit/BLP or inside
#'   expenditure for CES/AIDS on routes using this scale.
#' @param priceOutside Optional outside-good price.
#' @param priceStart Optional equilibrium price starting values.
#' @param labels Product labels.
#' @param revenueRetentionPre Optional positive seller revenue-retention vector
#'   applied before marginal-cost recovery.
#' @param ... Additional arguments for the selected model's constructor when
#'   supplying demand parameters.
#' @return An \code{AntitrustFit} object.
#' @details Match the model to a row where \code{specify} is TRUE in
#'   \code{\link{supportedModels}}. The model-specific inputs section
#'   links to family help for parameters and restrictions.
#' @seealso \code{\link{pnb}}, \code{\link{supportedModels}}, \code{\link{sim}},
#'   \code{\link{calibrate}}, \code{\link{simulate}},
#'   \code{\link{calcBLPintegration}}
#' @examples
#' fit <- specify("logit", "bertrand", prices = c(2, 2.2, 2.5),
#'   ownerPre = c("A", "B", "C"),
#'   parameters = list(alpha = -2, meanval = c(.6, .4, .2)),
#'   insideSize = 100)
#' coef(fit)$alpha
#' @export
specify <- function(demand, conduct = NULL, prices, parameters, ownerPre,
                    shares = NULL, margins = NULL, quantities = NULL,
                    insideSize = 1,
                    priceOutside, priceStart,
                    labels = paste("Prod", 1:length(prices), sep = ""),
                    variant = "standard", output = NULL,
                    baseline = c("solve", "observed"),
                    revenueRetentionPre = NULL, ...) {
    spec <- .architecture_model_spec(demand, conduct, variant)
    baseline <- match.arg(baseline)

    if (!.model_registry_supports(spec, "specify")) {
        stop("specify() currently supports the registered standard model variants and BLP parameter loading; ALM variants require their model-specific calibration.")
    }
    if (identical(baseline, "observed") &&
        (!identical(spec$variant, "standard") ||
         !spec$demand %in% c("logit", "ces"))) {
        stop("baseline = 'observed' is supported only for standard supplied-parameter Logit/CES models.")
    }
    if (!is.list(parameters)) {
        stop("'parameters' must be a list.")
    }

    dots <- list(...)
    specification_args <- c(
        list(demand = spec$demand, conduct = spec$conduct,
             prices = prices, parameters = parameters,
             ownerPre = ownerPre, shares = shares, margins = margins,
             quantities = quantities, insideSize = insideSize,
             variant = spec$variant, output = output,
             baseline = baseline,
             revenueRetentionPre = revenueRetentionPre),
        if (!missing(priceOutside)) list(priceOutside = priceOutside) else list(),
        if (!missing(priceStart)) list(priceStart = priceStart) else list(),
        list(labels = labels),
        dots
    )
    forbidden <- intersect(names(dots), c(
        "ownerPost", "mcDelta", "subset", "pricePost", "mcPre", "mcPost",
        "reservePost", "productsPost", "mcfunPost", "vcfunPost",
        "dmcfunPost", "bargpowerPost", "capacitiesPost"
    ))
    if (identical(spec$demand, "logit_cap")) {
        forbidden <- setdiff(forbidden, "capacitiesPost")
    }
    if (spec$conduct %in% c("bargaining", "bargaining2nd")) {
        ## Preserve the legacy parameterized bargaining constructor boundary.
        forbidden <- setdiff(forbidden, "bargpowerPost")
    }
    if (length(forbidden)) {
        stop("'", forbidden[[1]], "' is a simulation scenario; supply it to simulate().")
    }
    stack_post <- intersect(names(dots), c("productsPost", "mcfunPost",
                                           "vcfunPost", "dmcfunPost",
                                           "isLeaderPost"))
    if (length(stack_post)) {
        stop("'", stack_post[[1]], "' is a Stackelberg simulation scenario; supply it to simulate().")
    }
    if (spec$demand %in% c("linear", "loglin") && is.null(quantities)) {
        stop("'quantities' must be supplied when specifying Linear or LogLin demand.")
    }
    ## The refactor BLP builder currently covers the calibrated price-only
    ## random coefficient used by the observed-data API.  Preserve the legacy
    ## constructor for existing higher-dimensional BLP specifications rather
    ## than silently dropping characteristics or demographic interactions.
    blp_price_only <- identical(spec$demand, "blp") &&
        .blp_price_only_parameters(parameters)
    if (identical(spec$demand, "blp") && !blp_price_only &&
        spec$conduct %in% c("auction2nd", "bargaining")) {
        stop("Multidimensional BLP specification currently supports Bertrand, Cournot, and MonCom conduct. BLP auction and bargaining remain price-random-coefficient-only.")
    }
    if (blp_price_only &&
        spec$conduct %in% c("bertrand", "moncom", "cournot", "auction2nd", "bargaining")) {
        ## These arguments are explicit formals of specify(), so they are not
        ## present in `dots`.  Forward them to the BLP builder along with the
        ## product labels used by the model slots and retained metadata.
        blp_dots <- dots
        if (!missing(priceOutside)) blp_dots$priceOutside <- priceOutside
        if (!missing(priceStart)) blp_dots$priceStart <- priceStart
        blp_dots$labels <- labels
        result <- .specify_blp_conduct_fit(
            spec = spec, prices = prices, parameters = parameters,
            ownerPre = ownerPre, shares = shares, margins = margins,
            insideSize = insideSize, output = output, dots = blp_dots,
            specification_args = specification_args
        )
        if (!missing(priceStart)) {
            if (!is.numeric(priceStart) || length(priceStart) != length(prices) ||
                any(!is.finite(priceStart))) {
                stop("'priceStart' must be a finite numeric vector with one value per product.")
            }
            result@model@priceStart <- as.numeric(priceStart)
        }
        if (!is.null(revenueRetentionPre)) {
            result@model <- setRetention(result@model, revenueRetentionPre)
            result@model@mcPre <- calcMC(result@model, TRUE)
            result@model@mcPost <- calcMC(result@model, FALSE)
        }
        result@model <- .initialize_cost_state(result@model)
        result <- .retain_fit_metadata(result)
        result <- initialize_baseline_state(result, baseline = baseline)
        return(result)
    }
    if (identical(spec$demand, "blp")) {
        ## Reaching here means !blp_price_only: demographic, characteristic,
        ## or nested BLP heterogeneity is present, so specify() falls through
        ## to the legacy sim() constructor below. That constructor reads
        ## integration configuration only from `parameters` (as
        ## `demand.param`); unlike .specify_blp_conduct_fit() above, it does
        ## not see top-level specify() arguments at all. Merge the same
        ## integration-related names here, with top-level dots taking
        ## precedence, so integration/draws/drawWeights/etc. supplied as
        ## top-level specify() arguments are not silently dropped just
        ## because demographic parameters happen to also be present.
        for (name in intersect(names(dots), .blp_integration_dot_names())) {
            parameters[[name]] <- dots[[name]]
        }
    }
    sim_shares <- if (spec$demand %in% c("linear", "loglin")) {
        quantities / sum(quantities)
    } else {
        shares
    }
    constructor_args <- list(
        prices = prices,
        shares = sim_shares,
        margins = margins,
        supply = spec$conduct,
        demand = switch(spec$demand,
                        linear = "Linear",
                        aids = "AIDS",
                        loglin = "LogLin",
                        logit = "Logit",
                        ces = "CES",
                        logit_nests = "LogitNests",
                        ces_nests = "CESNests",
                        logit_cap = "LogitCap",
                        blp = "BLP"),
        demand.param = parameters,
        ownerPre = ownerPre,
        ownerPost = ownerPre,
        insideSize = insideSize,
        labels = labels,
        ## The public baseline mode is translated to an internal legacy
        ## constructor switch.  Direct sim()/calibrate() calls retain their
        ## historical solve default because they never pass this argument.
        solve_equilibrium = identical(baseline, "solve")
    )
    constructor_args$revenueRetentionPre <- revenueRetentionPre
    if (!missing(priceOutside)) constructor_args$priceOutside <- priceOutside
    if (!missing(priceStart)) constructor_args$priceStart <- priceStart
    if (!is.null(output)) constructor_args$output <- output
    duplicate_core <- intersect(names(dots), names(constructor_args))
    if (length(duplicate_core)) {
        stop("argument(s) supplied more than once: ", paste(duplicate_core, collapse = ", "))
    }

    captured <- .capture_architecture_conditions(
        do.call(.legacy_sim_constructor, c(constructor_args, dots)),
        internal_shares = spec$demand %in% c("linear", "loglin")
    )
    model <- captured$value
    if (spec$demand %in% c("linear", "loglin")) {
        ## The legacy parameterized constructor exposes its quantity input
        ## through the historical `shares` argument and validates that slot as
        ## a share vector.  Restore the explicit quantity scale for the new
        ## API, then refresh cost state using the supplied structural demand.
        model@quantities <- quantities
        model@shares <- quantities / sum(quantities)
        model@pricePre <- prices
        model@mcPre <- calcMC(model, preMerger = TRUE)
        model@mcPost <- calcMC(model, preMerger = FALSE)
        model@pricePost <- calcPrices(model, preMerger = FALSE,
                                      subset = rep(TRUE, length(prices)))
    }
    model <- .initialize_cost_state(model)
    fit <- new(
        "AntitrustFit",
        spec = spec,
        model = model,
        parameters = .model_parameters(model),
        observed = c(list(
            prices = prices,
            shares = shares,
            margins = margins,
            quantities = quantities,
            ownerPre = ownerPre,
            labels = labels
        ),
        if (!missing(priceOutside)) list(priceOutside = priceOutside) else list(),
        if (!missing(priceStart)) list(priceStart = priceStart) else list(),
        if (!is.null(output)) list(output = output) else list()),
        diagnostics = c(list(
            status = "completed",
            source = "specified",
            route = "specify",
            model_class = class(model)[[1]],
            solver = if (identical(spec$conduct, "bargaining") &&
                        !is.null(dots$solver)) dots$solver else "nleqslv",
            specification_args = specification_args,
            warnings = captured$warnings,
            messages = captured$messages
        ), if (spec$conduct == "moncom") .moncom_diagnostics(model) else list())
    )
    fit <- .retain_fit_metadata(fit)
    initialize_baseline_state(fit, baseline = baseline)
}


## Apply the quality/entry environmental changes of one CounterfactualStep to
## `model`, before that step's ownership/cost/capacity/bargaining/exit
## changes are solved.  Entry expands the product dimension first, so
## same-step ownership/cost vectors are validated against the expanded
## model exactly like any other sequential-dimension-changing field.
.apply_step_environment <- function(model, step) {
    entrants <- step@changes$entry
    if (!is.null(entrants)) {
        for (one_entrant in entrants) {
            model <- .expand_entrant(model, one_entrant)
        }
        if (methods::is(model, "CESNests")) {
            active <- model@subset
            if (!is.null(step@changes$exit)) {
                active <- active & .counterfactual_subset(step@changes$exit, length(active), model@labels)
            }
            counts <- tabulate(model@nests[active], nbins = nlevels(model@nests))
            unidentified <- levels(model@nests)[counts > 1L & model@slopes$sigma == 0]
            if (length(unidentified)) {
                stop("Entry into nest '", unidentified[1L], "' requires a within-nest CES elasticity. ",
                     "Specify the baseline with a positive nest scale and consistent quality weights before adding a second product.")
            }
        }
    }
    quality <- step@changes$quality
    if (!is.null(quality)) {
        before <- model@slopes$meanval
        model <- .apply_quality(model, quality)
        attr(model, "antitrust_meanval_pre") <- before
    }
    model
}

## `costs` may be supplied as a plain positional vector (existing,
## fixed-dimension behavior) or, once the market has changed dimension via
## entry/exit, as a named vector resolved against the model's current
## active labels.
.resolve_step_costs <- function(model, costs) {
    if (is.null(costs)) return(costs)
    expected <- if (methods::is(model, "Cournot")) {
        nrow(model@quantities)
    } else {
        length(model@prices)
    }
    if (is.null(names(costs))) {
        if (length(costs) != expected) {
            stop("'costs' must match the current fitted market dimension; use a named vector after entry")
        }
        return(costs)
    }
    .resolve_named_shock(costs, model@labels, model@subset, "costs", default = 0)
}

.resolve_step_ownership <- function(model, ownership) {
    if (is.matrix(ownership) && methods::is(model, "Bertrand")) {
        # Cournot stores plant and market labels separately. Ownership is by plant.
        n <- if (methods::is(model, "Cournot")) nrow(model@productsPre) else length(model@labels)
        if (any(dim(ownership) != n)) {
            stop("'ownership' matrix must be ", n, " x ", n,
                 " for the current products, including entrants and inactive products; got ",
                 nrow(ownership), " x ", ncol(ownership),
                 ". Resize the matrix or update active products by name.")
        }
    }
    if (is.null(ownership) || is.matrix(ownership) || is.null(names(ownership))) {
        return(ownership)
    }
    labels <- model@labels
    active <- if (methods::is(model, "Cournot")) {
        labels <- labels[[1L]]
        rowSums(model@productsPre) > 0L
    } else if (.hasSlot(model, "subset")) {
        model@subset
    } else rep(TRUE, length(labels))
    if (anyDuplicated(labels)) stop("named 'ownership' requires unique fitted labels")
    if (!(is.character(ownership) || is.numeric(ownership) || is.factor(ownership)) ||
        anyNA(ownership) || any(!nzchar(as.character(ownership))) ||
        (is.numeric(ownership) && any(!is.finite(ownership)))) {
        stop("named 'ownership' must supply a valid firm identifier for each named product")
    }
    ownership <- stats::setNames(as.character(ownership), names(ownership))
    replacements <- .resolve_named_shock(ownership, labels, active, "ownership",
                                          default = NA_character_)
    owners <- .model_owner_ids(model)
    if (is.null(owners)) {
        weights <- model@ownerPre
        groups <- max.col(weights, ties.method = "first")
        if (!isTRUE(all(weights == outer(groups, groups, "==")))) {
            stop("named 'ownership' requires full common ownership; supply an ownership matrix for fractional interests")
        }
        owners <- labels[groups]
    }
    selected <- !is.na(replacements)
    owners[selected] <- replacements[selected]
    owners
}

## Cost state separates a calibrated structural primitive from the current
## result slots.  Constant-cost models use the retained baseline and apply
## cumulative `mcDelta`; quantity-dependent Cournot/Stackelberg models keep
## their cost-function closures and evaluate them at the current quantities.
## Bertrand-family cost shocks compound multiplicatively except for the legacy
## additive second-score auction convention.  `current` may be shorter than
## `step_shock` when a prior step added an entrant; pad with 0 (no prior shock
## for a product that did not yet exist).
.compound_costs <- function(current, step_shock, mode = "multiplicative") {
    if (is.null(step_shock)) return(current)
    if (is.null(current)) current <- rep(0, length(step_shock))
    if (length(current) < length(step_shock)) {
        current <- c(current, rep(0, length(step_shock) - length(current)))
    } else if (length(step_shock) < length(current)) {
        stop("'costs' must match the current fitted market dimension; use a named vector after entry")
    }
    if (identical(mode, "additive")) {
        current + step_shock
    } else {
        (1 + current) * (1 + step_shock) - 1
    }
}

## Entry-expanded supported models carry the entrant's supplied marginal
## cost in their persistent cost state.  The fallback delta calculation below
## remains for direct legacy objects that do not carry that state.
.merge_entry_cost_deltas <- function(model, entrants, step_shock) {
    if (is.null(entrants)) return(step_shock)
    ## Entry-expanded supported models carry each entrant's supplied cost in
    ## the persistent cost state.  Applying an inferred delta on top would
    ## re-identify that cost from a synthetic margin and can also move every
    ## incumbent when ownership has changed.  Legacy objects without the
    ## state attribute retain the compatibility calculation below.
    if (!is.null(.cost_state(model)) && !is.null(.cost_state(model)$base)) {
        if (is.null(step_shock)) return(numeric(length(model@labels)))
        return(step_shock)
    }
    if (is.null(step_shock)) step_shock <- rep(0, length(model@labels))
    for (one_entrant in entrants) {
        idx <- match(one_entrant@label, model@labels)
        delta <- .entrant_cost_delta(model, one_entrant)
        step_shock[idx] <- (1 + step_shock[idx]) * (1 + delta) - 1
    }
    step_shock
}

## Solve one equilibrium: apply ownership/cost/capacity/bargaining/exit
## changes to the (already environment-adjusted) `model` and return the
## legacy S4 result.  This is the extracted core of the original one-step
## `simulate()`; it never reads or writes `fit@model` directly so it can be
## called repeatedly with a promoted current state for sequential paths.
.model_simulate_step <- function(fit, model, ownerPost = NULL, mcDelta = NULL,
                                 exit = NULL, subset = NULL, priceStart = NULL,
                                 capacitiesPost = NULL, bargpowerPost = NULL,
                                 revenueRetentionPost = NULL,
                                 solver = NULL, isMax = FALSE, dots = list()) {
    if (is.null(ownerPost)) ownerPost <- model@ownerPre
    owner_ids <- if (!is.matrix(ownerPost)) {
        as.character(ownerPost)
    } else {
        ids <- .model_owner_ids(model)
        if (.ownership_matches_ids(ownerPost, ids)) ids
    }
    nprods <- length(model@prices)
    has_subset_slot <- "subset" %in% methods::slotNames(model)
    current_subset <- if (has_subset_slot) {
        model@subset
    } else {
        rep(TRUE, nprods)
    }
    if (length(current_subset) != nprods) current_subset <- rep(TRUE, nprods)
    if (!is.null(exit)) {
        subset <- current_subset & .counterfactual_subset(
            exit, nprods, model@labels
        )
    }
    if (is.null(subset)) subset <- current_subset
    nmc <- if (methods::is(model, "Cournot")) {
        nrow(model@quantities)
    } else {
        nprods
    }
    if (is.null(mcDelta)) mcDelta <- rep(0, nmc)
    if (!is.numeric(mcDelta) || length(mcDelta) != nmc || anyNA(mcDelta)) {
        stop("'mcDelta' must be a numeric vector with the same length as the fitted cost units and no NAs.")
    }
    if (!is.logical(subset) || length(subset) != nprods || !any(subset)) {
        stop("'subset' must be a logical vector the same length as the fitted prices with at least one TRUE value.")
    }
    if (any(mcDelta > 0, na.rm = TRUE)) {
        warning("positive values of 'mcDelta' imply an INCREASE in marginal costs")
    }

    if (methods::is(model, "Auction2ndCap")) {
        if (is.matrix(ownerPost) || length(ownerPost) != nprods) {
            stop("'ownerPost' must be a length-k ownership vector for the capacity-constrained auction model.")
        }
        model@ownerPost <- ownerPost
    } else {
        model@ownerPost <- ownerPost
        model@ownerPost <- ownerToMatrix(model, preMerger = FALSE)
    }
    attr(model, "antitrust_owner_post") <- owner_ids
    model@mcDelta <- mcDelta
    if (!is.null(revenueRetentionPost)) {
        model <- setRetention(model, retentionPost = revenueRetentionPost)
    }
    if (!methods::is(model, "Auction2ndCap")) {
        model@subset <- subset
    }
    if (!is.null(capacitiesPost)) {
        if (methods::is(model, "Cournot")) {
            if (!is.numeric(capacitiesPost) || anyNA(capacitiesPost) || any(capacitiesPost < 0))
                stop("Plant capacities must be nonnegative numbers.")
            if (length(capacitiesPost) != nrow(model@quantities)) {
                stop("'capacitiesPost' must have the same length as the fitted plants.")
            }
        } else {
            if (!methods::is(model, "LogitCap")) {
                stop("'capacitiesPost' is only supported for LogitCap or homogeneous quantity games.")
            }
            if (length(capacitiesPost) != nprods) {
                stop("'capacitiesPost' must have the same length as the fitted prices.")
            }
        }
        model@capacitiesPost <- capacitiesPost
    }
    if (!is.null(bargpowerPost)) {
        if (!(fit@spec$conduct %in% c("bargaining", "bargaining2nd"))) {
            stop("'bargpowerPost' is only supported for bargaining fits.")
        }
        if (!is.numeric(bargpowerPost) || length(bargpowerPost) != nprods ||
            any(!is.finite(bargpowerPost)) || any(bargpowerPost < 0) ||
            any(bargpowerPost > 1)) {
            stop("'bargpowerPost' must be a numeric vector of values in [0, 1] with the same length as the fitted prices.")
        }
        model@bargpowerPost <- bargpowerPost
    }
    if (!is.null(priceStart)) {
        model@priceStart <- priceStart
    }
    if (methods::is(model, "Stackelberg")) {
        scenario_fields <- c("isLeaderPost", "productsPost", "mcfunPost",
                             "vcfunPost", "dmcfunPost")
        if (is.null(dots$isLeaderPost)) {
            model@isLeaderPost <- model@isLeaderPre
        } else {
            model@isLeaderPost <- dots$isLeaderPost
        }
        if (!is.null(dots$productsPost)) {
            model@productsPost <- dots$productsPost
        }
        if (!is.null(dots$mcfunPost)) {
            model@mcfunPost <- dots$mcfunPost
        }
        if (!is.null(dots$vcfunPost)) {
            model@vcfunPost <- dots$vcfunPost
        }
        if (!is.null(dots$dmcfunPost)) {
            model@dmcfunPost <- dots$dmcfunPost
        }
    }
    if (methods::is(model, "Auction2ndCap")) {
        if (!is.null(solver)) {
            stop("The capacity-constrained auction uses its existing equilibrium methods; 'solver' cannot be overridden.")
        }
        if (any(!subset)) {
            stop("'subset' is not supported for the capacity-constrained auction model.")
        }
        if (isTRUE(fit@diagnostics$constrain.reserve)) {
            model@reservePost <- model@reservePre
        } else {
            model@reservePost <- calcOptimalReserve(model, preMerger = FALSE)
        }
        model@mcPost <- calcMC(model, preMerger = FALSE, exAnte = FALSE)
        model@pricePost <- calcPrices(model, preMerger = FALSE, exAnte = FALSE)
        return(model)
    }
    if (methods::is(model, "Stackelberg")) {
        if (!is.null(solver)) {
            stop("Stackelberg uses its existing nonlinear quantity solver; 'solver' cannot be overridden.")
        }
        scenario_fields <- c("isLeaderPost", "productsPost", "mcfunPost",
                             "vcfunPost", "dmcfunPost")
        solver_args <- dots[setdiff(names(dots), scenario_fields)]
        model@quantityPost <- do.call(
            calcQuantities,
            c(list(object = model, preMerger = FALSE), solver_args)
        )
        ## The legacy Stackelberg constructor leaves the marginal-cost slots
        ## empty; downstream calcMC() computes them from equilibrium state.
        model@pricePost <- calcPrices(model, preMerger = FALSE)
        return(model)
    }
    if (methods::is(model, "Cournot")) {
        if (!is.null(solver)) {
            stop("Cournot uses its existing nonlinear quantity solver; 'solver' cannot be overridden.")
        }
        model@quantityPost <- do.call(calcQuantities, c(list(model, preMerger = FALSE), dots))
        ## The legacy Cournot constructor leaves the marginal-cost slots
        ## empty; downstream calcMC() computes them from the equilibrium
        ## quantities.  Preserve that result-object convention.
        model@pricePost <- calcPrices(model, preMerger = FALSE)
        return(model)
    }
    if (fit@spec$demand %in% c("aids", "pcaids", "pcaids_nests")) {
        if (!is.null(solver) && !identical(solver, "nleqslv")) {
            stop("AIDS uses its existing nonlinear price solver; 'solver' cannot be overridden.")
        }
        model@priceDelta <- do.call(calcPriceDelta, c(
            list(model, isMax = isMax, subset = subset), dots
        ))
    }
    model@mcPost <- calcMC(model, preMerger = FALSE)

    if (identical(solver, "zeta")) {
        # A downstream Logit bargaining subclass can supply its own markup.
        # Use it only when its ordinary price method solves that level-margin FOC.
        inherited_bargaining <- identical(fit@spec$conduct, "bargaining") &&
            identical(fit@spec$demand, "logit") &&
            identical(unname(as.character(methods::selectMethod("calcPrices",
                class(model)[[1L]])@defined)), "Logit")
        if (!inherited_bargaining && !class(model)[[1L]] %in% c("Logit", "CES", "LogitBLP", "LogitCournot",
                                       "CESCournot", "MonComLogit", "MonComCES", "MonComBLP",
                                       "BargainingLogit", "BargainingCES", "BargainingBLP"))
            stop("solver = 'zeta' is unavailable for this demand and conduct combination.")
        if (!isMax && !length(dots)) {
            price <- tryCatch(.zeta_prices(model, inherited_bargaining), error = function(e) NULL,
                              warning = function(w) NULL)
            if (!is.null(price)) {
                model@pricePost <- price
                return(model)
            }
        }
        solver <- NULL
    }
    if (identical(fit@spec$conduct, "bertrand")) {
        if (is.null(solver)) solver <- fit@diagnostics$solver
        solver <- match.arg(solver, c("nleqslv", "ag"))
        if (!(fit@spec$demand %in% c("logit", "ces", "logit_nests",
                                      "ces_nests", "logit_cap", "blp",
                                      "pcaids", "pcaids_nests")) &&
            identical(solver, "ag")) {
            stop("This model uses its existing nonlinear price solver; 'solver = \"ag\"' is not supported.")
        }
        if (identical(fit@spec$demand, "blp") && identical(solver, "ag")) {
            stop("BLP uses its existing nonlinear price solver; 'solver = \"ag\"' is not supported.")
        }
        if (identical(solver, "ag")) {
            model@pricePost <- calcPricesAG(model, preMerger = FALSE, isMax = isMax)
        } else if (fit@spec$demand %in% c("linear", "loglin", "aids",
                                           "pcaids", "pcaids_nests")) {
            ## These legacy price methods do not expose `isMax`; passing it
            ## through `...` would alter their optimizer call signature.
            model@pricePost <- do.call(calcPrices, c(
                list(model, preMerger = FALSE, subset = subset), dots
            ))
        } else {
            model@pricePost <- do.call(calcPrices, c(
                list(model, preMerger = FALSE, subset = subset, isMax = isMax), dots
            ))
        }
    } else if (identical(fit@spec$conduct, "cournot")) {
        if (!is.null(solver) && !identical(solver, "nleqslv")) {
            stop("Logit-Cournot uses its existing nonlinear price solver; 'solver' cannot be overridden.")
        }
        model@pricePost <- calcPrices(model, preMerger = FALSE)
    } else if (identical(fit@spec$conduct, "bargaining")) {
        if (is.null(solver)) solver <- fit@diagnostics$solver
        solver <- match.arg(solver, c("nleqslv", "ag"))
        if (identical(solver, "ag")) {
            model@pricePost <- calcPricesAG(model, preMerger = FALSE,
                                             isMax = isMax, subset = subset)
        } else {
            model@pricePost <- do.call(calcPrices, c(
                list(model, preMerger = FALSE, subset = subset, isMax = isMax), dots
            ))
        }
    } else {
        if (!is.null(solver)) {
            stop("This model uses its existing price solver; 'solver' cannot be overridden.")
        }
        ## Auction and second-score bargaining models retain their direct or
        ## model-specific equilibrium methods.  The legacy second-score
        ## methods intentionally do not receive a subset argument.
        model@pricePost <- calcPrices(model, preMerger = FALSE)
    }

    model
}


#' Resolve a sequence of counterfactual steps for a fitted structural model
#'
#' Continue a sequence of counterfactuals from its last solved market.
#' An extension implements this method when its users need to resume a
#' \code{CounterfactualPath}. For each additional step, carry forward the
#' previous outcome, apply the new changes and solve the equilibrium.
#' For example, a previously acquired product keeps its new owner, and an
#' additional efficiency applies to the cost already in force. The model's
#' cost convention determines how successive changes combine.
#'
#' Return the ordered model results in the list element named \code{results}.
#' Additional list elements are carried in the path's diagnostics so the
#' extension can recover any model-specific information on the next call.
#' @param object A fitted structural model, such as an \code{AntitrustFit}.
#' @param last_result The solved model object from the preceding step.
#' @param steps The ordered \code{CounterfactualStep} objects to solve next.
#' @param cumulative_costs For \code{AntitrustFit}, the compounded cost shock
#'   carried over from the path's previous steps.
#' @param solver,isMax Solver selection and maximum check carried forward
#'   when resuming an \code{AntitrustFit} path. See \code{\link{simulate}}.
#' @param ... Additional family-specific resume state.
#' @return A list whose \code{results} element contains the solved model objects,
#'   one per step, in order. Additional elements are family-specific.
#' @export
setGeneric("simulate_steps", function(object, last_result, steps, ...) {
    standardGeneric("simulate_steps")
})

#' @rdname simulate_steps
#' @export
setMethod("simulate_steps", "AntitrustFit", function(object, last_result, steps,
                                                     cumulative_costs = NULL, solver = NULL,
                                                     isMax = FALSE, ...) {
    last_step <- steps[[1L]]
    state <- .promote_post_to_pre(last_result, last_step)
    .model_simulate_steps(object, state, steps, initial_costs = cumulative_costs,
                          solver = solver, isMax = isMax)
})

## Solve every step of a multi-step Counterfactual in order, promoting the
## solved state between steps so step t+1 begins from step t's equilibrium
## (never resetting to the originally calibrated baseline).  Returns a list
## of legacy S4 results, one per step.
.model_simulate_steps <- function(fit, initial_model, steps, initial_costs = NULL,
                                  solver = NULL, isMax = FALSE) {
    state <- initial_model
    cumulative_costs <- initial_costs
    results <- vector("list", length(steps))
    for (i in seq_along(steps)) {
        step <- .resolve_product_combination(state, steps[[i]])
        baseline <- if (length(step@changes$entry)) state
        state <- .apply_step_environment(state, step)
        changes <- step@changes
        step_shock <- .resolve_step_costs(state, changes$costs)
        step_shock <- .merge_entry_cost_deltas(
            state, changes$entry, step_shock
        )
        state_cost <- .cost_state(state)
        cost_mode <- if (!is.null(state_cost) && !is.null(state_cost$mode)) {
            state_cost$mode
        } else {
            "multiplicative"
        }
        cumulative_costs <- .compound_costs(
            cumulative_costs, step_shock, mode = cost_mode
        )
        dots <- list()
        if (!is.null(changes$leader)) dots$isLeaderPost <- changes$leader
        if (!is.null(changes$products)) dots$productsPost <- changes$products
        result <- .model_simulate_step(
            fit, state,
            ownerPost = .resolve_step_ownership(state, changes$ownership),
            mcDelta = cumulative_costs,
            exit = changes$exit,
            capacitiesPost = changes$capacity,
            bargpowerPost = changes$bargaining,
            solver = solver, isMax = isMax, dots = dots
        )
        results[[i]] <- result
        if (!is.null(baseline)) attr(results[[i]], "equilibrium_baseline") <- baseline
        state <- .promote_post_to_pre(result, step)
    }
    out <- list(results = results, cumulative_costs = cumulative_costs)
    if (!is.null(solver)) out$solver <- solver
    if (isMax) out$isMax <- TRUE
    out
}

#' Simulate a counterfactual from a calibrated structural model
#'
#' Starting from a fitted market, solve for the prices or quantities that
#' would prevail under a proposed change. Supply the changes directly or
#' group them in a \code{\link{counterfactual}}. Changes within one step
#' take effect together and return the model's usual S4 result.
#'
#' Use \code{\link{add_step}} when the timing matters. For example, firms
#' may merge first and realize a cost saving later. The second step starts
#' from the ownership and costs in force after the first. A
#' \code{CounterfactualPath} retains both equilibria. To study a further
#' change from the last equilibrium, pass the path to \code{simulate}.
#' This S4 generic extends \code{\link[stats]{simulate}}. Models such as
#' \code{lm} keep the standard stats dispatch. Extensions supply their own
#' methods for additional \code{StructuralFit} subclasses.
#'
#' @param object An \code{AntitrustFit} returned by \code{\link{calibrate}}
#'   or \code{\link{specify}}, or a \code{CounterfactualPath} to resume from.
#' @param ownerPost Post-counterfactual ownership vector or matrix, or a
#'   \code{Counterfactual} object.
#' @param mcDelta Model-specific changes, usually proportional marginal
#'   cost shocks by product (by plant for general Cournot/Stackelberg).
#'   Second-score Logit uses additive cost levels. The capacity-based
#'   second-price auction uses proportional changes in capacity.
#' @param subset A length-k logical vector selecting products in the
#'   counterfactual equilibrium.
#' @param priceStart Optional price starting values.
#' @param capacitiesPost Optional post-counterfactual capacities for LogitCap
#'   or plant capacities for homogeneous Cournot and Stackelberg.
#' @param bargpowerPost Optional post-counterfactual bargaining powers for
#'   bargaining models.
#' @param revenueRetentionPost Optional positive seller revenue-retention
#'   vector for a one-step counterfactual.
#' @param solver Optional solver override.  The calibration solver is reused
#'   by default for Logit-Bertrand.
#'   For flat Logit and CES, \code{solver = "zeta"} uses a checked price update
#'   for Bertrand, Cournot, or bargaining and a direct solution for monopolistic competition.
#'   The update requires an outside good. CES Cournot uses output-market equations. Unnested BLP supports
#'   input and output Bertrand, bargaining, and monopolistic competition.
#'   The model's usual solver takes over if the update is inapplicable or fails
#'   the level pricing conditions.
#' @param isMax Whether to run the existing local profit-maximum check.
#' @param price_domain Counterfactual price domain. By default, input flat, nested, and capacity Logit
#'   and input BLP allow finite zero or negative rates. Other demand systems use
#'   positive prices. Set \code{price_domain = "positive"} to require positive rates.
#' @param nsim For objects that are not an \code{AntitrustFit} or
#'   \code{CounterfactualPath}, the number of simulated response vectors passed on
#'   to \code{\link[stats]{simulate}}.
#' @param seed For objects that are not an \code{AntitrustFit} or
#'   \code{CounterfactualPath}, an optional random seed passed on to
#'   \code{\link[stats]{simulate}}.
#' @param ... Additional arguments passed to the existing price solver.
#'   For Stackelberg fits, \code{isLeaderPost}, \code{productsPost},
#'   \code{mcfunPost}, \code{vcfunPost}, and \code{dmcfunPost} may be supplied as counterfactual
#'   structure; the remaining arguments are passed to the existing quantity
#'   solver.
#' @return For a one-step counterfactual, an existing S4 simulation-result
#'   object, such as \code{Logit} or \code{LogitCournot}. For a multi-step
#'   counterfactual, a \code{\linkS4class{CounterfactualPath}}.
#' @details The availability of scenario fields and solver options depends
#'   on the fitted model. Use \code{\link{supportedModels}} to look up
#'   its constructor or adapter and the corresponding family help.
#' @seealso See \dQuote{Simultaneous and staged counterfactuals} in \code{vignette("Workflow", package = "antitrust")}.
#' \code{\link{calibrate}}, \code{\link{specify}},
#'   \code{\link{counterfactual}}, \code{\link{add_step}},
#'   \code{\link{calcPriceDelta}}, \code{\link{supportedModels}}
#' @examples
#' # Buyers in an input market post rates. Allow the new rates to cross zero.
#' rates <- c(.2, .1, .3)
#' shares <- c(.405, .315, .18)
#' alpha <- .8
#' fit <- specify("logit", "bertrand", prices = rates,
#'   ownerPre = c("A", "B", "C"), output = FALSE, priceOutside = 1,
#'   parameters = list(alpha = alpha, meanval = log(shares / .1) -
#'                       alpha * (rates - 1)), baseline = "observed")
#' result <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' data.frame(before = calcPrices(fit), after = calcPrices(result, preMerger = FALSE),
#'            change = calcPriceDelta(result, levels = TRUE))
#' @importFrom stats simulate
#' @export
setGeneric("simulate", function(object, ...) standardGeneric("simulate"))

.antitrust_simulation_price_domain <- function(fit, price_domain) {
    signed_demand <- fit@spec$demand %in%
        c("logit", "logit_nests", "logit_cap", "blp")
    signed_input <- isTRUE(signed_demand) && methods::is(fit@model, "Logit") &&
        identical(fit@model@output, FALSE)
    if (is.null(price_domain)) return(if (signed_input) "real" else "positive")
    price_domain <- match.arg(price_domain, c("positive", "real"))
    if (identical(price_domain, "real") && !signed_input) {
        stop("price_domain = 'real' supports input flat/nested/capacity Logit and BLP simulation only.")
    }
    price_domain
}

.antitrust_check_simulated_rates <- function(result, price_domain) {
    models <- if (methods::is(result, "CounterfactualPath"))
        result@results else list(result)
    for (model in models) {
        if (!methods::is(model, "Logit") || isTRUE(model@output)) next
        for (pre in c(TRUE, FALSE)) {
            rates <- as.numeric(if (pre) model@pricePre else model@pricePost)
            active <- if (pre) attr(model, "antitrust_subset_pre", exact = TRUE) else
                model@subset
            if (is.null(active)) active <- rep(TRUE, length(rates))
            if (length(active) != length(rates) || anyNA(active) || !any(active)) {
                stop("Input price-level simulation has an invalid active-product map.")
            }
            bad <- which(active & (!is.finite(rates) |
                (identical(price_domain, "positive") & rates <= 0)))
            if (!length(bad)) next
            i <- bad[[1L]]
            finite <- rates[active & is.finite(rates)]
            category <- if (is.finite(rates[[i]]))
                "positive_domain_violation" else "invalid_price_solution"
            message <- if (identical(category, "positive_domain_violation"))
                "Input equilibrium has a nonpositive rate; use price_domain = 'real' to retain signed rates."
            else "Input equilibrium has a nonfinite active rate."
            stop(structure(list(
                message = message, call = NULL, category = category,
                price_domain = price_domain,
                minimum_rate = if (length(finite)) min(finite) else NA_real_,
                minimum_product = as.character(model@labels[[i]]),
                preMerger = pre),
                class = c("antitrust_price_domain_error", "error", "condition")))
        }
    }
    invisible(result)
}

.simulate_fit_method <- function(object, ownerPost = NULL, mcDelta = NULL,
                                 subset = NULL, priceStart,
                                 capacitiesPost = NULL, bargpowerPost = NULL,
                                 revenueRetentionPost = NULL,
                                 solver = NULL, isMax = FALSE,
                                 price_domain = NULL, ...) {
    args <- c(
        list(fit = object, ownerPost = ownerPost, mcDelta = mcDelta,
             subset = subset),
        if (!missing(priceStart)) list(priceStart = priceStart),
        list(capacitiesPost = capacitiesPost, bargpowerPost = bargpowerPost,
             revenueRetentionPost = revenueRetentionPost,
             solver = solver, isMax = isMax,
             price_domain = price_domain),
        list(...)
    )
    do.call(.simulate_antitrust_fit, args)
}

#' @rdname simulate
#' @export
setMethod("simulate", "AntitrustFit", .simulate_fit_method)

#' @rdname simulate
#' @export
setMethod("simulate", "CounterfactualPath", function(object, ownerPost = NULL,
                                                     price_domain = NULL, ...) {
    cf <- if (methods::is(ownerPost, "Counterfactual")) ownerPost else NULL
    if (is.null(cf)) {
        stop("simulate() on a CounterfactualPath requires a Counterfactual as its second argument.")
    }
    .resume_counterfactual_path(object, cf, price_domain)
})

#' @rdname simulate
#' @export
setMethod("simulate", "ANY", function(object, nsim = 1, seed = NULL, ...) {
    stats::simulate(object, nsim = nsim, seed = seed, ...)
})

.restore_path_owner_ids <- function(path, fit, result) {
    owner <- result@ownerPost
    if (!is.matrix(owner) || !is.null(.model_owner_ids(result, FALSE))) return(result)

    proposals <- lapply(path@steps, function(step) step@changes$ownership)
    changed <- which(!vapply(proposals, is.null, logical(1)))
    ids <- if (length(changed)) proposals[[max(changed)]] else fit@observed$ownerPre
    if (is.null(ids) || is.matrix(ids)) return(result)

    ids <- as.character(ids)
    entrant_count <- nrow(owner) - length(ids)
    if (entrant_count > 0L && is.character(result@labels)) {
        # Older saved paths retained the assignment but did not save firm IDs
        # alongside the matrix. A later entrant was given an independent firm.
        used <- unique(ids)
        entrant_labels <- result@labels[length(ids) + seq_len(entrant_count)]
        ids <- c(ids, make.unique(c(used, entrant_labels))[length(used) + seq_len(entrant_count)])
    }
    if (.ownership_matches_ids(owner, ids)) attr(result, "antitrust_owner_post") <- ids
    result
}

## Resume a CounterfactualPath by dispatching the new steps to whichever
## fit family originally produced it (via simulate_steps()), then splicing
## the results onto the path.  Family-specific resume state lives entirely
## in `diagnostics`. Forward family-specific fields into simulate_steps()
## by name. Whatever simulate_steps() returns beyond `results` becomes
## the new path's diagnostics, so this function never needs to know what
## that state means for any particular family.
.resume_counterfactual_path <- function(resume_path, cf, price_domain) {
    base_fit <- resume_path@diagnostics$fit
    if (is.null(base_fit)) {
        stop("'fit' CounterfactualPath does not retain enough diagnostics to resume simulation.")
    }
    own_domain <- methods::is(base_fit, "AntitrustFit")
    capacity_logit <- own_domain && identical(base_fit@spec$demand, "logit_cap")
    if (own_domain && is.null(price_domain)) {
        price_domain <- resume_path@diagnostics$price_domain
        if (capacity_logit && is.null(price_domain))
            price_domain <- base_fit@model@control.equ$price_domain
    }
    price_domain <- .antitrust_simulation_price_domain(base_fit, price_domain)
    last_result <- final_result(resume_path)
    if (own_domain) last_result <- .restore_path_owner_ids(resume_path, base_fit, last_result)
    if (own_domain && isFALSE(last_result@output) && methods::is(last_result, "Logit")) {
        attr(last_result, "antitrust_price_domain") <- price_domain
        attr(base_fit@model, "antitrust_price_domain") <- price_domain
    }
    if (capacity_logit) {
        base_fit@model@control.equ$price_domain <- price_domain
        last_result@control.equ$price_domain <- price_domain
    }
    validate_counterfactual(base_fit, cf)
    reserved <- if (own_domain) c("fit", "price_domain") else "fit"
    extra_state <- resume_path@diagnostics[setdiff(names(resume_path@diagnostics), reserved)]
    solved <- do.call(simulate_steps, c(
        list(base_fit, last_result, cf@steps), extra_state
    ))
    result <- new(
        "CounterfactualPath",
        initial = resume_path@initial,
        steps = c(resume_path@steps, cf@steps),
        results = c(resume_path@results, solved$results),
        diagnostics = c(list(fit = base_fit),
                        if (own_domain) list(price_domain = price_domain),
                        solved[setdiff(names(solved), "results")])
    )
    .antitrust_check_simulated_rates(result, price_domain)
    result
}

.simulate_antitrust_fit <- function(fit, ownerPost = NULL,
                     mcDelta = NULL,
                     subset = NULL,
                     priceStart, capacitiesPost = NULL,
                     bargpowerPost = NULL,
                     revenueRetentionPost = NULL,
                     solver = NULL, isMax = FALSE,
                     price_domain = NULL, ...) {
    dots <- list(...)
    price_domain <- .antitrust_simulation_price_domain(fit, price_domain)
    if (methods::is(fit@model, "Logit") && isFALSE(fit@model@output)) {
        attr(fit@model, "antitrust_price_domain") <- price_domain
    }
    if (identical(fit@spec$demand, "logit_cap")) {
        fit@model@control.equ$price_domain <- price_domain
    }
    cf <- if (methods::is(ownerPost, "Counterfactual")) ownerPost else NULL

    if (!.model_registry_supports(fit@spec, "simulate")) {
        stop("simulate() currently supports Linear, LogLin, AIDS, and PCAIDS Bertrand models; Logit/CES Bertrand, Cournot, Stackelberg, auction, and bargaining models; nested Logit/CES Bertrand models; LogitCap-Bertrand; and BLP simulations.")
    }

    model <- fit@model
    # The legacy solver stores ownership weights and discards the supplied firm IDs.
    observed_owners <- fit@observed$ownerPre
    if (.ownership_matches_ids(model@ownerPre, observed_owners)) {
        attr(model, "antitrust_owner_pre") <- as.character(observed_owners)
        if (.ownership_matches_ids(model@ownerPost, observed_owners)) {
            attr(model, "antitrust_owner_post") <- as.character(observed_owners)
        }
    }

    if (!is.null(cf)) {
        validate_counterfactual(fit, cf)
        conflicts <- c(
            if (!is.null(mcDelta)) "mcDelta",
            if (!is.null(subset)) "subset",
            if (!is.null(capacitiesPost)) "capacitiesPost",
            if (!is.null(bargpowerPost)) "bargpowerPost",
            if (!missing(priceStart)) "priceStart",
            intersect(names(dots), c("isLeaderPost", "productsPost",
                                     "mcfunPost", "vcfunPost", "dmcfunPost"))
        )
        if (length(conflicts)) {
            stop("cannot combine a Counterfactual with legacy scenario argument(s): ",
                 paste(unique(conflicts), collapse = ", "))
        }

        if (length(cf@steps) > 1L) {
            if (!is.null(revenueRetentionPost)) {
                stop("'revenueRetentionPost' is supported for one-step simulations; use sequential one-step fits for retention changes.")
            }
            solved <- .model_simulate_steps(fit, model, cf@steps, solver = solver, isMax = isMax)
            result <- new(
                "CounterfactualPath",
                initial = model,
                steps = cf@steps,
                results = solved$results,
                diagnostics = c(list(fit = fit, price_domain = price_domain), solved[setdiff(names(solved), "results")])
            )
            .antitrust_check_simulated_rates(result, price_domain)
            return(result)
        }

        step <- .resolve_product_combination(model, cf@steps[[1L]])
        model <- .apply_step_environment(model, step)
        changes <- step@changes
        if (!is.null(changes$leader)) dots$isLeaderPost <- changes$leader
        if (!is.null(changes$products)) dots$productsPost <- changes$products
        step_mc_delta <- .resolve_step_costs(model, changes$costs)
        step_mc_delta <- .merge_entry_cost_deltas(
            model, changes$entry, step_mc_delta
        )
        result <- .model_simulate_step(
            fit, model,
            ownerPost = .resolve_step_ownership(model, changes$ownership),
            mcDelta = step_mc_delta,
            exit = changes$exit,
            priceStart = if (!missing(priceStart)) priceStart,
            capacitiesPost = changes$capacity,
            bargpowerPost = changes$bargaining,
            revenueRetentionPost = revenueRetentionPost,
            solver = solver, isMax = isMax, dots = dots
        )
        .antitrust_check_simulated_rates(result, price_domain)
        return(.counterfactual_attach(result, fit, cf))
    }

    if (is.null(ownerPost)) {
        if (missing(ownerPost)) stop("'ownerPost' must be supplied for simulate().")
        stop("'ownerPost' must not be NULL for simulate().")
    }
    fields <- list(ownership = ownerPost, costs = mcDelta,
                   capacity = capacitiesPost, bargaining = bargpowerPost)
    fields <- fields[!vapply(fields, is.null, logical(1))]
    cf <- do.call(counterfactual, fields)
    result <- .model_simulate_step(
        fit, model,
        ownerPost = ownerPost, mcDelta = mcDelta, subset = subset,
        priceStart = if (!missing(priceStart)) priceStart,
        capacitiesPost = capacitiesPost, bargpowerPost = bargpowerPost,
        revenueRetentionPost = revenueRetentionPost,
        solver = solver, isMax = isMax, dots = dots
    )
    .antitrust_check_simulated_rates(result, price_domain)
    .counterfactual_attach(result, fit, cf)
}


#' Recalibrate a fitted antitrust model
#'
#' \code{update()} rebuilds the complete calibration call from the baseline inputs
#' stored in an \code{AntitrustFit}, applies the supplied replacements, and invokes
#' the target model's ordinary calibration routine.  It is intentionally not a
#' class conversion and is available for fits created by \code{calibrate()}.
#'
#' @param object An \code{AntitrustFit} returned by \code{calibrate()}.
#' @param ... Observed baseline data or model-specific calibration options
#'   to replace. Demand, conduct, and variant cannot be changed here.
#' @param evaluate If \code{FALSE}, return the reconstructed calibration call.
#' @return A newly calibrated \code{AntitrustFit}, or a call when \code{evaluate} is
#'   \code{FALSE}.
#' @examples
#' fit <- with(beer, calibrate("logit", "bertrand", prices = prices,
#'   shares = shares, margins = margins, ownerPre = ownerPre, labels = product))
#' # Refit without the two residual categories' margins. Keep their sales.
#' revised <- update(fit, margins = replace(beer$margins, 5:6, NA_real_))
#' c(full = coef(fit)$alpha, partial = coef(revised)$alpha)
#' @export
#' @exportS3Method stats::update AntitrustFit
update.AntitrustFit <- function(object, ..., evaluate = TRUE) {
    if (!methods::is(object, "AntitrustFit")) {
        stop("'object' must be an AntitrustFit returned by calibrate().")
    }
    calibration_args <- object@diagnostics$calibration_args
    if (!is.list(calibration_args) || is.null(names(calibration_args))) {
        if (identical(object@diagnostics$route, "respecify") ||
            !is.null(object@diagnostics$source_calibration_args)) {
            stop("update() requires a fit whose current specification was created by calibrate(); this fit was created by respecify()")
        }
        stop("this fit does not retain a calibration call; update() requires a fit created by calibrate()")
    }

    replacements <- list(...)
    if (length(replacements)) {
        if (is.null(names(replacements)) || any(!nzchar(names(replacements)))) {
            stop("update() arguments must be named calibration or model-specification arguments")
        }
        specification_replacements <- intersect(
            names(replacements), c("demand", "conduct", "variant")
        )
        if (length(specification_replacements)) {
            stop("update() reruns the same demand, conduct, and variant calibration; use respecify() for registered model transitions")
        }
        calibration_args[names(replacements)] <- replacements
    }
    if (!isTRUE(evaluate)) {
        return(as.call(c(list(quote(antitrust::calibrate)), calibration_args)))
    }
    do.call(calibrate, calibration_args)
}


#' Respecify a fitted antitrust model
#'
#' Translate a fitted market under an economically defined relationship
#' between the source and target models. For example, moving from Logit
#' Bertrand to Logit Cournot can keep the fitted demand parameters and
#' recover the costs consistent with quantity competition. The original
#' margin observations need not agree with the target model.
#'
#' \code{\link{model_transition}} describes what each translation preserves.
#' A change in demand may require the analyst to supply a curvature
#' parameter, or may match the original demand and its derivatives only at
#' the baseline. To fit the target model to observed margins, use
#' \code{\link{calibrate}}. Package authors can define a \code{respecify}
#' method for their own \code{StructuralFit} subclass.
#'
#' For Logit-to-CES translations, a zero outside price becomes one before
#' converting baseline quantity shares to expenditure shares. For CES-to-Logit
#' translations, an outside price of one becomes zero after converting to
#' quantity shares. Other outside prices carry across as supplied. These
#' conventions apply to flat and nested demand and preserve the presence of
#' an outside good.
#' @param object An \code{AntitrustFit} returned by \code{calibrate()} or \code{specify()}.
#' @param demand Optional target demand-system name.
#' @param conduct Optional target conduct name.
#' @param variant Optional target model variant.
#' @param ... Transition-specific target primitives. Depending on the
#'   registered transition, these may include \code{alpha}, \code{gamma}, \code{nests}, and
#'   \code{sigma}.
#' @return A newly constructed \code{AntitrustFit} under the target specification.
#' @seealso \code{\link{specify}}, \code{\link{update.AntitrustFit}},
#'   \code{\link{model_transition}}
#' @examples
#' fit <- specify("logit", "bertrand", prices = c(2, 2.2, 2.5),
#'   ownerPre = c("A", "B", "C"),
#'   parameters = list(alpha = -2, meanval = c(.6, .4, .2)),
#'   insideSize = 100)
#' cournot_fit <- respecify(fit, conduct = "cournot")
#' summary(cournot_fit)$spec$id
#' @export
setGeneric("respecify", function(object, ...) standardGeneric("respecify"))

#' @rdname respecify
#' @export
setMethod("respecify", "AntitrustFit", function(object, demand = NULL,
                                                conduct = NULL, variant = NULL,
                                                ...) {
    .respecify_antitrust_fit(object, demand = demand, conduct = conduct,
                             variant = variant, ...)
})

.respecify_antitrust_fit <- function(fit, demand = NULL, conduct = NULL,
                      variant = NULL, ...) {
    extras <- list(...)
    if (length(extras) &&
        (is.null(names(extras)) || any(!nzchar(names(extras))))) {
        stop("respecify() transition arguments must be named")
    }
    allowed_extras <- c("alpha", "gamma", "nests", "sigma",
                        "bargpowerPre", "bargpowerPost")
    unsupported_extras <- setdiff(names(extras), allowed_extras)
    if (length(unsupported_extras)) {
        stop("unsupported respecify() transition argument(s): ",
             paste(unsupported_extras, collapse = ", "))
    }

    source <- fit@spec
    target <- model_spec(
        demand = if (is.null(demand)) source$demand else demand,
        conduct = if (is.null(conduct)) source$conduct else conduct,
        variant = if (is.null(variant)) source$variant else variant
    )
    if (identical(source$id, target$id)) {
        stop("respecify() requires a different registered model specification")
    }
    transition <- .model_transition_entry(source, target)
    if (identical(transition$handler, "portable")) {
        missing_required <- setdiff(transition$required_arguments, names(extras))
        if (length(missing_required)) {
            stop("respecify() transition from '", source$id, "' to '",
                 target$id, "' requires explicit target primitive(s): ",
                 paste(missing_required, collapse = ", "))
        }
        unexpected <- setdiff(names(extras), transition$required_arguments)
        if (length(unexpected)) {
            stop("respecify() transition from '", source$id, "' to '",
                 target$id, "' does not accept transition-specific argument(s): ",
                 paste(unexpected, collapse = ", "))
        }
    }

    if (identical(transition$handler, "demand")) {
        translated <- .translate_antitrust_demand(fit, target, transition,
                                                  extras)
        result <- translated$fit
        result@parameters <- .model_parameters(result@model)
        result@observed <- list(
            prices = translated$state$prices,
            shares = translated$shares,
            margins = fit@observed$margins,
            quantities = translated$state$quantities,
            ownerPre = translated$state$owner
        )
        ## Demand translation builds a target fit through specify(), then
        ## replaces the identifying observations with the translated state.
        ## Preserve the translated outside price and carry forward source
        ## metadata used by downstream adapters.
        result <- .retain_fit_metadata(result)
        source_metadata <- fit@observed
        for (name in c("labels", "priceStart", "output", "insideSize")) {
            if (!is.null(source_metadata[[name]])) {
                result@observed[[name]] <- source_metadata[[name]]
            }
        }
        if (is.null(result@observed$priceOutside)) {
            result@observed$priceOutside <- source_metadata$priceOutside
        }
        result@diagnostics$source <- "respecify"
        result@diagnostics$route <- "respecify"
        result@diagnostics$transition <- list(
            from = source$id,
            to = target$id,
            kind = transition$kind,
            required_arguments = transition$required_arguments,
            retained = transition$retain,
            derived = transition$derived,
            discarded = transition$discarded,
            recomputed = transition$recompute,
            invalidated = transition$invalidate,
            calibration_required = transition$calibration_required
        )
        result@diagnostics$translation <- translated$diagnostics
        ## Retain the older diagnostic name for callers of the pilot API.
        result@diagnostics$local_translation <- translated$diagnostics
        result@diagnostics$source_calibration_args <-
            fit@diagnostics$calibration_args

        ## A translated fit was not calibrated under its target specification.
        ## Preserve the source call only as provenance; never turn it into a
        ## synthetic target calibration call.
        result@diagnostics$calibration_args <- NULL
        return(result)
    }

    portable <- fit@parameters[intersect(transition$retain,
                                         names(fit@parameters))]
    missing_portable <- setdiff(transition$retain, names(portable))
    if (length(missing_portable)) {
        for (name in missing_portable) {
            if (.hasSlot(fit@model, name)) {
                portable[[name]] <- methods::slot(fit@model, name)
            }
        }
    }
    missing_portable <- setdiff(transition$retain, names(portable))
    if (length(missing_portable)) {
        stop("source fit does not contain portable parameter(s): ",
             paste(missing_portable, collapse = ", "))
    }

    ## The legacy second-price auction constructor interprets Logit mean
    ## utilities relative to the outside good.  Preserve that convention when
    ## moving a fitted Logit model into auction2nd so conduct comparisons remain
    ## numerically compatible with the established simulation workflow.
    auction_meanval_normalization <- NULL
    if (identical(source$demand, "logit") &&
        identical(target$demand, "logit") &&
        identical(target$conduct, "auction2nd") &&
        "meanval" %in% names(portable)) {
        share_outside <- 1 - sum(fit@model@shares)
        if (is.finite(share_outside) && share_outside >= 1e-10) {
            portable$meanval <- log(fit@model@shares) - log(share_outside)
            auction_meanval_normalization <- "outside-good"
        } else {
            auction_meanval_normalization <- "source"
        }
    }

    ## The legacy Auction2ndLogit object stores the value index at the
    ## observed prices (and its calcShares method deliberately omits the
    ## price term).  A target Logit-family object instead stores mean utility
    ## at the outside-good price.  Undo that auction convention when moving
    ## back to a price-based conduct model, including the no-outside-good
    ## reference-product normalization.
    if (identical(source$demand, "logit") &&
        identical(source$conduct, "auction2nd") &&
        identical(target$demand, "logit") &&
        !identical(target$conduct, "auction2nd") &&
        "meanval" %in% names(portable)) {
        auction_prices <- as.numeric(fit@model@pricePre)
        auction_shares <- as.numeric(fit@model@shares)
        auction_alpha <- as.numeric(portable$alpha)[1L]
        if (length(auction_prices) != length(auction_shares) ||
            length(auction_prices) != length(portable$meanval) ||
            !is.finite(auction_alpha) ||
            any(!is.finite(auction_prices)) ||
            any(!is.finite(auction_shares)) ||
            any(auction_shares <= 0)) {
            stop("auction-to-Logit respecification requires finite prices, shares, and alpha")
        }
        share_outside <- 1 - sum(auction_shares)
        if (is.finite(share_outside) && share_outside >= 1e-10) {
            price_outside <- if ("priceOutside" %in% methods::slotNames(fit@model)) {
                as.numeric(fit@model@priceOutside)[1L]
            } else {
                0
            }
            if (!is.finite(price_outside)) price_outside <- 0
            portable$meanval <- log(auction_shares) - log(share_outside) -
                auction_alpha * (auction_prices - price_outside)
            auction_meanval_normalization <- "outside-good-reverse"
        } else {
            reference <- if ("normIndex" %in% methods::slotNames(fit@model)) {
                as.integer(fit@model@normIndex)[1L]
            } else {
                NA_integer_
            }
            if (is.na(reference) || reference < 1L ||
                reference > length(auction_shares)) reference <- 1L
            portable$meanval <- log(auction_shares / auction_shares[reference]) -
                auction_alpha * (auction_prices - auction_prices[reference])
            portable$meanval[reference] <- 0
            auction_meanval_normalization <- "reference-product-reverse"
        }
    }

    baseline <- fit@diagnostics$calibration_args
    if (!is.list(baseline)) baseline <- fit@diagnostics$specification_args
    if (!is.list(baseline)) {
        stop("this fit does not retain the baseline inputs needed for respecify()")
    }
    prices <- baseline$prices
    owner_pre <- baseline$ownerPre
    if (is.null(prices) || is.null(owner_pre)) {
        stop("source fit does not retain prices and ownerPre needed for respecify()")
    }

    specify_args <- list(
        demand = target$demand,
        conduct = target$conduct,
        variant = target$variant,
        prices = prices,
        parameters = portable,
        ownerPre = owner_pre,
        revenueRetentionPre = getRetention(fit, TRUE)
    )
    if (target$demand %in% c("logit", "ces")) {
        specify_args$parameters$normIndex <- fit@model@normIndex
    }
    ## These are observed baseline quantities used to construct the target
    ## state, not identifying margins.  In particular, margins are deliberately
    ## omitted from the respecification call.
    for (name in c("shares", "quantities", "insideSize", "priceOutside",
                   "priceStart", "labels")) {
        if (!is.null(baseline[[name]])) specify_args[[name]] <- baseline[[name]]
    }

    result <- .specify_from_fit(c(specify_args, extras))
    result@parameters <- portable
    result@observed <- fit@observed
    result@diagnostics$source <- "respecify"
    result@diagnostics$route <- "respecify"
        result@diagnostics$transition <- list(
            from = source$id,
            to = target$id,
            kind = transition$kind,
            required_arguments = transition$required_arguments,
            retained = transition$retain,
            derived = transition$derived,
            discarded = transition$discarded,
            recomputed = transition$recompute,
            invalidated = transition$invalidate,
            calibration_required = transition$calibration_required
    )
    if (!is.null(auction_meanval_normalization)) {
        result@diagnostics$transition$meanval_normalization <-
            auction_meanval_normalization
    }
    ## A portable respecification is not a calibration under the target
    ## specification.  Keep any source call as provenance only.
    result@diagnostics$source_calibration_args <-
        fit@diagnostics$calibration_args
    result@diagnostics$calibration_args <- NULL
    result
}


.architecture_model_spec <- function(demand, conduct, variant = "standard") {
    if (inherits(demand, "antitrust_model_spec")) {
        if (!is.null(conduct)) {
            stop("'conduct' must be omitted when 'demand' is a model specification.")
        }
        requested_variant <- .normalize_variant_name(variant)
        if (!identical(requested_variant, "standard") &&
            !identical(requested_variant, demand$variant)) {
            stop("'variant' conflicts with the supplied model specification.")
        }
        demand
    } else {
        model_spec(demand = demand, conduct = conduct, variant = variant)
    }
}


## BLP calibration/specification has a dedicated adapter that returns its
## AntitrustFit directly.  Normalize its observed metadata to the same
## baseline contract as the ordinary legacy-constructor route so updates,
## respecifications, and downstream adapters can recover labels, orientation,
## outside-good price, and starting values without inspecting implementation
## details of the BLP helper.
.retain_fit_metadata <- function(fit) {
    model <- fit@model
    observed <- fit@observed
    if (!is.list(observed)) observed <- list()
    metadata_models <- list(model)
    for (slot_name in c("labels", "priceOutside", "priceStart", "output",
                        "insideSize")) {
        for (metadata_model in metadata_models) {
            if (slot_name %in% methods::slotNames(metadata_model)) {
                value <- methods::slot(metadata_model, slot_name)
                if (length(value)) {
                    observed[[slot_name]] <- value
                    break
                }
            }
        }
    }
    fit@observed <- observed
    fit
}


.legacy_constructor <- function(name) {
    get(name, envir = asNamespace("antitrust"), inherits = FALSE)
}


.legacy_sim_constructor <- function(...) {
    get(".sim_legacy", envir = asNamespace("antitrust"), inherits = FALSE)(...)
}


.model_parameters <- function(model) {
    if (methods::is(model, "Auction2ndCap")) {
        list(sellerCostParms = model@sellerCostParms,
             buyerValuation = model@buyerValuation,
             reservePre = model@reservePre,
             reservePost = model@reservePost)
    } else if (methods::is(model, "PCAIDSNests")) {
        list(slopes = model@slopes, intercepts = model@intercepts,
             mktElast = model@mktElast, knownElast = model@knownElast,
             knownElastIndex = model@knownElastIndex,
             nests = model@nests, nestsParms = model@nestsParms)
    } else if (methods::is(model, "PCAIDS")) {
        list(slopes = model@slopes, intercepts = model@intercepts,
             mktElast = model@mktElast, knownElast = model@knownElast,
             knownElastIndex = model@knownElastIndex)
    } else if (methods::is(model, "AIDS")) {
        list(slopes = model@slopes, intercepts = model@intercepts,
             mktElast = model@mktElast)
    } else if (methods::is(model, "LogLin")) {
        list(slopes = model@slopes, intercepts = model@intercepts)
    } else if (methods::is(model, "Linear")) {
        list(slopes = model@slopes, intercepts = model@intercepts)
    } else if (methods::is(model, "Stackelberg")) {
        list(slopes = model@slopes, intercepts = model@intercepts,
             mktElast = model@mktElast, isLeaderPre = model@isLeaderPre)
    } else if (methods::is(model, "Cournot")) {
        list(slopes = model@slopes, intercepts = model@intercepts,
             mktElast = model@mktElast)
    } else if (methods::is(model, "Bertrand") && is.list(model@slopes)) {
        model@slopes
    } else if (methods::is(model, "Bertrand")) {
        list(slopes = model@slopes)
    } else {
        list()
    }
}


# The legacy constructor uses shares to carry baseline state through a
# transition. Keep the notice in diagnostics, but only warn callers who
# actually supplied redundant shares to specify() or sim().
.specify_from_fit <- function(args) {
    withCallingHandlers(do.call(specify, args), warning = .internal_share_notice)
}

.internal_share_notice <- function(w) {
    msg <- conditionMessage(w)
    if (startsWith(msg, "'shares' argument is only used for BLP demand") &&
        endsWith(msg, "shares will be ignored.")) {
        invokeRestart("muffleWarning")
    }
}

# A fitted baseline has no ownership change by construction. Validation
# still runs, including all other warnings and errors.
.baseline_ownership <- function(expr) {
    withCallingHandlers(expr, warning = .baseline_ownership_notice)
}

.baseline_ownership_notice <- function(w) {
    if (identical(conditionMessage(w), "'ownerPost' and 'ownerPre' are the same"))
        invokeRestart("muffleWarning")
}

.capture_architecture_conditions <- function(expr, internal_shares = FALSE) {
    warnings <- character()
    messages <- character()
    value <- withCallingHandlers(
        force(expr),
        warning = function(condition) {
            message_text <- conditionMessage(condition)
            warnings <<- c(warnings, message_text)
            if (internal_shares) .internal_share_notice(condition)
            .baseline_ownership_notice(condition)
        },
        message = function(condition) {
            message_text <- conditionMessage(condition)
            messages <<- c(messages, message_text)
            invokeRestart("muffleMessage")
        }
    )
    list(value = value, warnings = warnings, messages = messages)
}
