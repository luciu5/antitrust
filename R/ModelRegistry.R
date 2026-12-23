#' Describe a demand/conduct model combination
#'
#' @aliases print.antitrust_model_spec
#' @param demand A human-readable demand-system name, such as \code{"logit"}
#'   or \code{"ces"}.
#' @param conduct A human-readable conduct name, such as \code{"bertrand"}
#'   or \code{"cournot"}.
#' @param variant A model-specific calibration variant. The default is
#'   \code{"standard"}. \code{"alm"} selects a supported calibration
#'   that infers an unobserved outside share. Second-score auctions
#'   use the conduct name \code{"auction2nd"}.
#' @return A small object of class \code{antitrust_model_spec} containing
#'   normalized model names.
#' @details The print method displays the normalized demand, conduct
#'   and variant and returns the specification invisibly.
#' @examples
#' model_spec("logit", "bertrand")
#' @export
model_spec <- function(demand, conduct, variant = "standard") {
    if (missing(demand) || length(demand) != 1L || is.na(demand)) {
        stop("'demand' must be a single model name.")
    }
    if (missing(conduct) || length(conduct) != 1L || is.na(conduct)) {
        stop("'conduct' must be a single conduct name.")
    }
    conduct_text <- tolower(trimws(as.character(conduct)))
    conduct_text <- gsub("[[:space:]._-]+", "", conduct_text)
    if (conduct_text %in% c("vertical", "verticalbarg", "verticalbargaining")) {
        stop("vertical bargaining models moved to the 'vertical' package; use vertical::model_spec() or vertical::calibrate().")
    }

    demand_text <- tolower(trimws(as.character(demand)))
    demand_text <- gsub("[[:space:].-]+", "_", demand_text)
    variant_aliases <- c(
        logit_alm = "logit",
        logitalm = "logit",
        logit_nests_alm = "logit_nests",
        logitnestsalm = "logit_nests",
        ces_alm = "ces",
        cesalm = "ces"
    )
    if (demand_text %in% names(variant_aliases)) {
        requested_variant <- .normalize_variant_name(variant)
        if (!missing(variant) && !identical(requested_variant, "standard") &&
            !identical(requested_variant, "alm")) {
            stop("variant is inconsistent with the ALM demand alias.")
        }
        demand <- variant_aliases[[demand_text]]
        variant <- "alm"
    } else {
        demand <- .normalize_demand_name(demand)
        variant <- .normalize_variant_name(variant)
    }
    conduct <- .normalize_conduct_name(conduct)
    entry <- .model_registry_entry(demand, conduct, variant)
    if (is.null(entry)) {
        stop(demand, " / ", conduct, " currently not supported.")
    }

    structure(
        list(
            demand = demand,
            conduct = conduct,
            variant = variant,
            id = entry$id
        ),
        class = c("antitrust_model_spec", "list")
    )
}


#' List demand/conduct combinations supported by antitrust
#'
#' @return A data frame with one row per implemented model. Columns
#'   \code{demand}, \code{conduct} and \code{variant} identify the model.
#'   \code{class} identifies its S4 result; \code{calibrator} records its
#'   legacy constructor or calibration adapter. The logical columns
#'   \code{calibrate}, \code{specify} and \code{simulate} report the
#'   supported operations. \code{observed_synthetic} names the model's
#'   observed synthetic inversion when available, and equals
#'   \code{"unsupported"} otherwise.
#'   The logical columns \code{path}, \code{ownership}, \code{combine}, \code{costs},
#'   \code{entry}, \code{exit}, \code{quality}, \code{tariff} and \code{quota}
#'   indicate support for sequential scenarios and individual changes.
#'   \code{welfare} indicates consumer compensating variation for a solved
#'   scenario with suitable inputs. Flags do not guarantee every combination.
#'   \code{validation} identifies the main economic condition checked by
#'   \code{checkEquilibrium()}. \code{full_check} names the extra test for
#'   eligible cases or \code{none}. Neither column certifies a particular solution.
#'   Payment identities check accounting only. Quantity games use plant optimality conditions.
#' @details Read across one row to find out which operations are available
#'   for an economic model. For example, to fit margins under Logit demand
#'   and Cournot competition, find the row for that pair and check its
#'   \code{calibrate} column. The linked family documentation describes
#'   which counterfactuals the fitted model can solve. To change assumptions
#'   on an existing fit, consult \code{\link{model_transition}}.
#' @section Model-specific inputs:
#' Use the \code{calibrator} column to locate the legacy constructor
#' or calibration adapter. Family help describes required moments,
#' units, structural parameters and solver controls.
#' \itemize{
#'   \item \code{\link{logit}}, \code{\link{logit.nests}},
#'     \code{\link{logit.cap}}, and \code{\link{ces}} cover quantity or
#'     expenditure shares, nesting, capacities and the ALM variants.
#'   \item \code{\link{linear}}, \code{\link{loglinear}},
#'     \code{\link{aids}} and \code{\link{pcaids}} cover quantities,
#'     diversion, and elasticity anchors.
#'   \item The BLP adapter uses \code{\link{calibrate}} for price
#'     heterogeneity and \code{\link{specify}} for supplied
#'     coefficients. See \code{\link{calcBLPintegration}} and
#'     \code{\link{profileBLP}} for integration and identification.
#'   \item \code{\link{cournot}} and \code{\link{stackelberg}} describe
#'     plant quantities, cost functions, capacities and leadership.
#'   \item \code{\link{auction2nd.logit}} and \code{\link{auction2nd.cap}}
#'     cover sale probabilities, conditional margins and reserves.
#'     \code{\link{bargaining.logit}} and \code{\link{bargaining.ces}}
#'     document bargaining weights and margin units.
#'   \item \code{\link{moncom.logit}} and \code{\link{moncom.ces}}
#'     cover atomistic pricing and its observed margin inputs.
#' }
#' See \code{vignette("Models", package = "antitrust")} for the
#' economics and the executable conduct comparison.
#' @seealso \code{\link{model_spec}}, \code{\link{calibrate}},
#'   \code{\link{specify}}, \code{\link{synthetic_market}}
#' @examples
#' head(supportedModels()[c("demand", "conduct", "calibrate", "specify", "simulate")])
#' @export
supportedModels <- function() {
    registry <- .model_registry()
    do.call(rbind, lapply(registry, function(entry) {
        flags <- .model_counterfactual_capabilities(entry)
        family <- .eq_class_family(entry$class)
        data.frame(
            demand = entry$demand,
            conduct = entry$conduct,
            variant = if (is.null(entry$variant)) "standard" else entry$variant,
            class = entry$class,
            calibrator = entry$calibrator,
            calibrate = entry$calibrate,
            specify = entry$specify,
            simulate = entry$simulate,
            observed_synthetic = entry$observed_synthetic,
            path = entry$simulate,
            as.list(flags[c("ownership", "combine", "costs", "entry", "exit", "quality", "tariff", "quota")]),
            welfare = !entry$class %in% c("LogLin", "Auction2ndCap"),
            validation = switch(family, price = "stationarity", margin = "stationarity",
                quantity = "quantity_kkt", capacity = "complementarity",
                payment = "payment_identity", "unavailable"),
            full_check = if (family == "price") "curvature" else "none",
            stringsAsFactors = FALSE,
            row.names = entry$id
        )
    }))
}


## Explicit fitted-model transitions.  These are deliberately narrower than
## the model registry: a transition is allowed only when the source and target
## specifications have portable structural primitives and a tested target
## construction path.  This is not a general S4 coercion table.
.model_transition_registry <- local({
    entries <- list(
        list(from = "logit", to = "logit_nests",
             kind = "conditional-translation", required_arguments = c("nests", "sigma"),
             retain = c("alpha", "prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = character(),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces", to = "ces_nests",
             kind = "conditional-translation", required_arguments = c("nests", "sigma"),
             retain = c("gamma", "prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = character(),
             recompute = c("marginal costs", "target supply state")),
        list(from = "logit_nests", to = "logit",
             kind = "structural-restriction", required_arguments = character(),
             retain = c("alpha", "prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("nests", "sigma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces_nests", to = "ces",
             kind = "structural-restriction", required_arguments = character(),
             retain = c("gamma", "prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("nests", "sigma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "logit", to = "ces",
             kind = "algebraic-translation", required_arguments = c("gamma"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("alpha"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces", to = "logit",
             kind = "algebraic-translation", required_arguments = c("alpha"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("gamma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "logit_nests", to = "ces_nests",
             kind = "algebraic-translation", required_arguments = c("gamma"),
             retain = c("nests", "lambda", "prices", "quantities", "ownership", "conduct"),
             derived = c("sigma", "meanval"), discarded = c("alpha"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces_nests", to = "logit_nests",
             kind = "algebraic-translation", required_arguments = c("alpha"),
             retain = c("nests", "sigmaCES", "prices", "quantities", "ownership", "conduct"),
             derived = c("sigma", "meanval"), discarded = c("gamma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "logit_nests", to = "ces",
             kind = "algebraic-translation", required_arguments = c("gamma"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("alpha", "nests", "sigma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces_nests", to = "logit",
             kind = "algebraic-translation", required_arguments = c("alpha"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("gamma", "nests", "sigma"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "logit", to = "ces_nests",
             kind = "conditional-translation", required_arguments = c("gamma", "nests", "sigma"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("alpha"),
             recompute = c("marginal costs", "target supply state")),
        list(from = "ces", to = "logit_nests",
             kind = "conditional-translation", required_arguments = c("alpha", "nests", "sigma"),
             retain = c("prices", "quantities", "ownership", "conduct"),
             derived = c("meanval"), discarded = c("gamma"),
             recompute = c("marginal costs", "target supply state"))
    )
    ## Linear and LogLin are canonical local representations of any supported
    ## differentiable demand for which the target constructor accepts supplied
    ## slopes and intercepts.  Add these declarative records to the same
    ## registry rather than hiding the family expansion in the dispatcher.
    first_order_demands <- c("logit", "logit_nests", "ces", "ces_nests",
                             "aids", "linear", "loglin")
    first_order <- lapply(setdiff(first_order_demands, "linear"),
                          function(from) list(
        from = from, to = "linear",
        kind = "first-order-linearization",
        required_arguments = character(),
        retain = c("prices", "quantities", "ownership", "conduct"),
        derived = c("slopes", "intercepts"), discarded = character(),
        recompute = c("marginal costs", "target supply state")
    ))
    first_order <- c(first_order, lapply(
        setdiff(first_order_demands, "loglin"), function(from) list(
            from = from, to = "loglin",
            kind = "first-order-loglinearization",
            required_arguments = character(),
            retain = c("prices", "quantities", "ownership", "conduct"),
            derived = c("slopes", "intercepts"), discarded = character(),
            recompute = c("marginal costs", "target supply state")
        )))
    entries <- c(entries, first_order)
    function() entries
})

.model_transition_entry <- function(from, to) {
    if (!identical(from$conduct, to$conduct) ||
        !identical(from$variant, to$variant)) {
        ## Conduct transitions retain portable demand primitives and rebuild
        ## the target supply state.  Target-specific conduct primitives are
        ## never inferred by this dispatcher.
        conduct_required <- if (to$conduct %in% c("bargaining", "bargaining2nd") &&
                                !identical(from$conduct, to$conduct)) {
            "bargpowerPre"
        } else {
            character()
        }
        entries <- list(
            list(from = "logit", to = "logit", kind = "conduct_change",
                 required_arguments = conduct_required,
                 retain = c("alpha", "meanval"),
                 derived = character(),
                 discarded = c("source conduct-specific supply state"),
                 recompute = c("marginal costs", "target supply state")),
            list(from = "ces", to = "ces", kind = "conduct_change",
                 required_arguments = conduct_required,
                 retain = c("gamma", "alpha", "meanval", "shareInside"),
                 derived = character(),
                 discarded = c("source conduct-specific supply state"),
                 recompute = c("marginal costs", "target supply state")))
    } else {
        entries <- .model_transition_registry()
    }
    matches <- Filter(function(entry) {
        identical(entry$from, from$demand) && identical(entry$to, to$demand)
    }, entries)
    target_entry <- .model_registry_entry(to$demand, to$conduct, to$variant)
    if (length(matches) && !is.null(target_entry) &&
        isTRUE(target_entry$specify)) {
        entry <- matches[[1L]]
        entry$from <- from$id
        entry$to <- to$id
        if (is.null(entry$calibration_required)) {
            entry$calibration_required <- FALSE
        }
        entry$handler <- if (identical(from$demand, to$demand)) {
            "portable"
        } else {
            "demand"
        }
        return(entry)
    }
    stop("respecify() transition from '", from$id, "' to '",
         to$id, "' is not supported; use update() to recalibrate the target model")
}


#' Check how a fitted market can be translated to another model
#'
#' Before changing demand or conduct with \code{\link{respecify}}, look
#' up the source and target specifications to see what the new model can
#' retain and what the analyst must supply. For example, moving from flat
#' to nested Logit requires nest membership and within-nest parameters,
#' while preserving the fitted price coefficient.
#' @param from The source specification returned by \code{\link{model_spec}}.
#' @param to The desired target specification returned by \code{\link{model_spec}}.
#' @return A named list. \code{kind} describes the translation and
#'   \code{required_arguments} lists the additional inputs for
#'   \code{respecify()}. \code{retain}, \code{derived}, \code{discarded}
#'   and \code{recompute} describe what happens to the source parameters
#'   and supply conditions. An unsupported pair raises an error.
#' @seealso \code{\link{supportedModels}}, \code{\link{respecify}}
#' @examples
#' flat <- model_spec("logit", "bertrand")
#' nested <- model_spec("logit_nests", "bertrand")
#' transition <- model_transition(flat, nested)
#' transition[c("required_arguments", "retain", "recompute")]
#' @export
model_transition <- function(from, to) {
    .validate_model_spec(from, "from")
    .validate_model_spec(to, "to")
    .model_transition_entry(from, to)
}

.validate_model_spec <- function(spec, argument) {
    valid_shape <- inherits(spec, "antitrust_model_spec") &&
        is.list(spec) &&
        identical(names(spec), c("demand", "conduct", "variant", "id")) &&
        all(vapply(spec, function(value) {
            is.character(value) && length(value) == 1L &&
                !is.na(value) && nzchar(value)
        }, logical(1)))
    if (!valid_shape) {
        stop("'", argument,
             "' must be an antitrust_model_spec returned by model_spec().",
             call. = FALSE)
    }
    canonical <- try(
        model_spec(spec$demand, spec$conduct, spec$variant),
        silent = TRUE
    )
    if (inherits(canonical, "try-error") || !identical(canonical, spec)) {
        stop("'", argument,
             "' must be a valid antitrust_model_spec returned by model_spec().",
             call. = FALSE)
    }
    invisible(spec)
}


#' @export
print.antitrust_model_spec <- function(x, ...) {
    cat("antitrust model specification\n")
    cat("  demand:  ", x$demand, "\n", sep = "")
    cat("  conduct: ", x$conduct, "\n", sep = "")
    cat("  variant: ", x$variant, "\n", sep = "")
    invisible(x)
}


.normalize_demand_name <- function(demand) {
    demand <- tolower(trimws(as.character(demand)))
    demand <- gsub("[[:space:].-]+", "_", demand)
    aliases <- c(
        logitblp = "blp",
        cournotblp = "blp",
        logitnests = "logit_nests",
        logit_nests = "logit_nests",
        cesnests = "ces_nests",
        ces_nests = "ces_nests",
        logitcap = "logit_cap",
        logit_cap = "logit_cap",
        pcaidsnests = "pcaids_nests",
        pcaids_nests = "pcaids_nests",
        auction2ndcap = "auction2nd_cap",
        auction2nd_cap = "auction2nd_cap",
        loglin = "loglin"
    )
    if (demand %in% names(aliases)) aliases[[demand]] else demand
}


.normalize_conduct_name <- function(conduct) {
    conduct <- tolower(trimws(as.character(conduct)))
    conduct <- gsub("[[:space:]._-]+", "", conduct)
    aliases <- c(
        bertrand = "bertrand",
        cournot = "cournot",
        auction2nd = "auction2nd",
        auction2 = "auction2nd",
        bargaining = "bargaining",
        bargaining2nd = "bargaining2nd",
        bargaining2 = "bargaining2nd",
        moncom = "moncom",
        monopolisticcompetition = "moncom",
        stackelberg = "stackelberg",
        stack = "stackelberg"
    )
    if (conduct %in% names(aliases)) aliases[[conduct]] else conduct
}


.normalize_variant_name <- function(variant) {
    if (length(variant) != 1L || is.na(variant)) {
        stop("'variant' must be a single model variant name.")
    }
    variant <- tolower(trimws(as.character(variant)))
    variant <- gsub("[[:space:]._-]+", "", variant)
    aliases <- c(
        default = "standard", standard = "standard", alm = "alm",
        auction2nd = "auction2nd", auction2 = "auction2nd",
        second = "auction2nd", secondscore = "auction2nd"
    )
    if (variant %in% names(aliases)) aliases[[variant]] else variant
}


.model_registry_key <- function(demand, conduct, variant = "standard") {
    variant <- .normalize_variant_name(variant)
    if (identical(variant, "standard")) {
        paste(demand, conduct, sep = "::")
    } else {
        paste(demand, conduct, variant, sep = "::")
    }
}


.model_registry <- local({
    entries <- list(
        list(id = "linear::bertrand", demand = "linear", conduct = "bertrand",
             class = "Linear", calibrator = "linear", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "aids::bertrand", demand = "aids", conduct = "bertrand",
             class = "AIDS", calibrator = "aids", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "loglin::bertrand", demand = "loglin", conduct = "bertrand",
             class = "LogLin", calibrator = "loglinear", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "logit::bertrand", demand = "logit", conduct = "bertrand",
             class = "Logit", calibrator = "logit", calibrate = TRUE,
             specify = TRUE, simulate = TRUE, baseline_only = TRUE),
        list(id = "logit::moncom", demand = "logit", conduct = "moncom",
             class = "MonComLogit", calibrator = "moncom.logit",
             calibrate = TRUE, specify = TRUE, simulate = TRUE),
        list(id = "logit::cournot", demand = "logit", conduct = "cournot",
             class = "LogitCournot", calibrator = "logit.cournot", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "logit::auction2nd", demand = "logit", conduct = "auction2nd",
             class = "Auction2ndLogit", calibrator = "auction2nd.logit", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "logit::bargaining", demand = "logit", conduct = "bargaining",
             class = "BargainingLogit", calibrator = "bargaining.logit", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "logit::bargaining2nd", demand = "logit", conduct = "bargaining2nd",
             class = "Bargaining2ndLogit", calibrator = "bargaining2nd.logit", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "ces::bertrand", demand = "ces", conduct = "bertrand",
             class = "CES", calibrator = "ces", calibrate = TRUE,
             specify = TRUE, simulate = TRUE, baseline_only = TRUE),
        list(id = "ces::moncom", demand = "ces", conduct = "moncom",
             class = "MonComCES", calibrator = "moncom.ces",
             calibrate = TRUE, specify = TRUE, simulate = TRUE),
        list(id = "ces::cournot", demand = "ces", conduct = "cournot",
             class = "CESCournot", calibrator = "ces.cournot", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "ces::auction2nd", demand = "ces", conduct = "auction2nd",
             class = "Auction2ndCES", calibrator = "auction2nd.ces", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "ces::bargaining", demand = "ces", conduct = "bargaining",
             class = "BargainingCES", calibrator = "bargaining.ces", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "ces::bargaining2nd", demand = "ces", conduct = "bargaining2nd",
             class = "Bargaining2ndCES", calibrator = "bargaining2nd.ces", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "logit_nests::bertrand", demand = "logit_nests", conduct = "bertrand",
             class = "LogitNests", calibrator = "logit.nests", calibrate = TRUE,
             specify = TRUE, simulate = TRUE, baseline_only = TRUE),
        list(id = "ces_nests::bertrand", demand = "ces_nests", conduct = "bertrand",
             class = "CESNests", calibrator = "ces.nests", calibrate = TRUE,
             specify = TRUE, simulate = TRUE, baseline_only = TRUE),
        list(id = "logit_cap::bertrand", demand = "logit_cap", conduct = "bertrand",
             class = "LogitCap", calibrator = "logit.cap", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "pcaids::bertrand", demand = "pcaids", conduct = "bertrand",
             class = "PCAIDS", calibrator = "pcaids", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "pcaids_nests::bertrand", demand = "pcaids_nests",
             conduct = "bertrand", class = "PCAIDSNests",
             calibrator = "pcaids.nests", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "blp::bertrand", demand = "blp", conduct = "bertrand",
             class = "LogitBLP", calibrator = "blp", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "blp::moncom", demand = "blp", conduct = "moncom",
             class = "MonComBLP", calibrator = "blp", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "blp::cournot", demand = "blp", conduct = "cournot",
             class = "CournotBLP", calibrator = "blp", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "blp::auction2nd", demand = "blp", conduct = "auction2nd",
             class = "Auction2ndBLP", calibrator = "blp", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "blp::bargaining", demand = "blp", conduct = "bargaining",
             class = "BargainingBLP", calibrator = "blp", calibrate = TRUE,
             specify = TRUE, simulate = TRUE),
        list(id = "auction2nd_cap::auction2nd", demand = "auction2nd_cap",
             conduct = "auction2nd", class = "Auction2ndCap",
             calibrator = "auction2nd.cap", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "linear::cournot", demand = "linear", conduct = "cournot",
             class = "Cournot", calibrator = "cournot", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "loglin::cournot", demand = "loglin", conduct = "cournot",
             class = "Cournot", calibrator = "cournot", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "linear::stackelberg", demand = "linear", conduct = "stackelberg",
             class = "Stackelberg", calibrator = "stackelberg", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "loglin::stackelberg", demand = "loglin", conduct = "stackelberg",
             class = "Stackelberg", calibrator = "stackelberg", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "logit::bertrand::alm", demand = "logit", conduct = "bertrand",
             variant = "alm", class = "LogitALM", calibrator = "logit.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE, baseline_only = TRUE),
        list(id = "logit::cournot::alm", demand = "logit", conduct = "cournot",
             variant = "alm", class = "LogitCournotALM",
             calibrator = "logit.cournot.alm", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "ces::bertrand::alm", demand = "ces", conduct = "bertrand",
             variant = "alm", class = "CESALM", calibrator = "ces.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE, baseline_only = TRUE),
        list(id = "ces::cournot::alm", demand = "ces", conduct = "cournot",
             variant = "alm", class = "CESCournotALM",
             calibrator = "ces.cournot.alm", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "logit_nests::bertrand::alm", demand = "logit_nests",
             conduct = "bertrand", variant = "alm", class = "LogitNestsALM",
             calibrator = "logit.nests.alm", calibrate = TRUE,
             specify = FALSE, simulate = TRUE, baseline_only = TRUE),
        list(id = "logit_cap::bertrand::alm", demand = "logit_cap",
             conduct = "bertrand", variant = "alm", class = "LogitCapALM",
             calibrator = "logit.cap.alm", calibrate = TRUE,
             specify = FALSE, simulate = TRUE),
        list(id = "logit::auction2nd::alm", demand = "logit",
             conduct = "auction2nd", variant = "alm",
             class = "Auction2ndLogitALM", calibrator = "auction2nd.logit.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE),
        list(id = "ces::auction2nd::alm", demand = "ces",
             conduct = "auction2nd", variant = "alm",
             class = "Auction2ndCESALM", calibrator = "auction2nd.ces.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE),
        list(id = "logit::bargaining::alm", demand = "logit",
             conduct = "bargaining", variant = "alm",
             class = "BargainingLogitALM", calibrator = "bargaining.logit.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE),
        list(id = "ces::bargaining::alm", demand = "ces",
             conduct = "bargaining", variant = "alm",
             class = "BargainingCESALM", calibrator = "bargaining.ces.alm",
             calibrate = TRUE, specify = FALSE, simulate = TRUE)
    )
    ## Observed synthetic capability is deliberately narrower than calibration.
    observed_handlers <- c(
        "linear::bertrand" = "linear_bertrand",
        "loglin::bertrand" = "loglin_bertrand",
        "pcaids::bertrand" = "pcaids_bertrand",
        "logit::bertrand::alm" = "logit_bertrand_alm",
        "logit::cournot::alm" = "logit_cournot_alm",
        "logit::auction2nd::alm" = "logit_auction2nd_alm",
        "logit::bargaining::alm" = "logit_bargaining_alm",
        "ces::bertrand::alm" = "ces_bertrand_alm",
        "ces::cournot::alm" = "ces_cournot_alm",
        "ces::auction2nd::alm" = "ces_auction2nd_alm",
        "ces::bargaining::alm" = "ces_bargaining_alm",
        "logit_nests::bertrand::alm" = "logit_nests_bertrand_alm",
        "logit::bertrand" = "logit_bertrand",
        "logit::moncom" = "logit_moncom",
        "ces::bertrand" = "ces_bertrand",
        "ces::moncom" = "ces_moncom",
        "logit::cournot" = "logit_cournot",
        "ces::cournot" = "ces_cournot",
        "logit::auction2nd" = "logit_auction2nd",
        "ces::auction2nd" = "ces_auction2nd",
        "logit::bargaining" = "logit_bargaining",
        "ces::bargaining" = "ces_bargaining",
        "logit::bargaining2nd" = "logit_bargaining2nd",
        "ces::bargaining2nd" = "ces_bargaining2nd",
        "logit_nests::bertrand" = "logit_nests_bertrand",
        "ces_nests::bertrand" = "ces_nests_bertrand"
    )
    entries <- lapply(entries, function(entry) {
        entry$observed_synthetic <- if (entry$id %in% names(observed_handlers)) {
            unname(observed_handlers[[entry$id]])
        } else "unsupported"
        entry
    })
    registry <- stats::setNames(entries, vapply(entries, `[[`, character(1), "id"))
    function() registry
})


.model_registry_entry <- function(demand, conduct, variant = "standard") {
    .model_registry()[[.model_registry_key(demand, conduct, variant)]]
}


.model_registry_supports <- function(spec, operation) {
    entry <- .model_registry_entry(spec$demand, spec$conduct, spec$variant)
    !is.null(entry) && isTRUE(entry[[operation]])
}

## These flags mirror the concrete state-transition methods in
## CounterfactualPromotion.R.  Entry and quality intentionally have separate
## sets: quality can reuse the inherited demand-state method for a few
## descendants whose entry primitive is not yet supported. BLP remains an
## explicit rejection.

.model_counterfactual_capabilities <- function(spec) {
    variant <- if (is.null(spec$variant)) "standard" else spec$variant
    entry <- .model_registry_entry(spec$demand, spec$conduct, variant)
    if (is.null(entry)) return(stats::setNames(logical(), character()))
    cls <- entry$class
    c(
        ownership = TRUE,
        combine = cls %in% c("Logit", "LogitNests", "LogitALM", "LogitNestsALM"),
        costs = TRUE,
        exit = cls != "Auction2ndCap",
        capacity = cls %in% c("LogitCap", "LogitCapALM", "Cournot", "Stackelberg"),
        bargaining = spec$conduct %in% c("bargaining", "bargaining2nd"),
        leader = cls == "Stackelberg",
        core = FALSE,
        products = cls == "Stackelberg",
        tariff = FALSE,
        quota = FALSE,
        quality = cls %in% .quality_supported_classes,
        entry = cls %in% .entry_supported_classes
    )
}
