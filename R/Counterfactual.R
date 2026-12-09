#' A single simultaneous set of counterfactual changes
#'
#' \code{CounterfactualStep} stores economic-environment changes applied in
#' one equilibrium solve. Use \code{\link{respecify}} to translate to a
#' registered model or \code{\link{calibrate}} to fit a different model
#' from observations. \code{update()} recalibrates the current specification
#' after changes to its observations or calibration options.
#'
#' @slot changes A named list of supplied change fields.
#' @export
#' @exportClass CounterfactualStep
setClass(
    "CounterfactualStep",
    representation(changes = "list"),
    prototype = prototype(changes = list())
)

#' An ordered sequence of counterfactual steps
#'
#' \code{Counterfactual} stores an ordered sequence of \code{CounterfactualStep}
#' objects. A \code{Counterfactual} returned by \code{counterfactual()} has exactly one
#' step; \code{add_step()} appends additional steps to be solved sequentially,
#' each starting from the equilibrium produced by the previous step.
#'
#' @slot steps A list of \code{CounterfactualStep} objects.
#' @export
#' @exportClass Counterfactual
setClass(
    "Counterfactual",
    representation(steps = "list"),
    prototype = prototype(steps = list()),
    validity = function(object) {
        if (!length(object@steps)) {
            return("'steps' must contain at least one CounterfactualStep")
        }
        if (!all(vapply(object@steps, methods::is, logical(1), "CounterfactualStep"))) {
            return("all elements of 'steps' must be CounterfactualStep objects")
        }
        TRUE
    }
)

#' A new single-product entrant firm
#'
#' \code{Entrant} describes a new single-product firm that may be added to a
#' calibrated Logit- or CES-family market via the \code{entry} counterfactual
#' field. Market-level structural parameters (e.g. the demand price
#' coefficient) are inherited from the current model; only product-level
#' primitives are supplied here.
#'
#' @slot label A unique product label for the entrant.
#' @slot meanval The entrant's mean valuation, on the same scale as the
#'   fitted model's calibrated \code{meanval} values.
#' @slot cost The entrant's constant marginal cost.
#' @slot priceStart A starting price used to initialize the equilibrium
#'   solver and to compute the entrant's implied share.
#' @slot extras Additional product characteristics such as nest membership, capacity or buyer bargaining power.
#' @export
#' @exportClass Entrant
setClass(
    "Entrant",
    representation(
        label = "character",
        meanval = "numeric",
        cost = "numeric",
        priceStart = "numeric",
        extras = "list"
    ),
    prototype = prototype(extras = list()),
    validity = function(object) {
        if (length(object@label) != 1L || is.na(object@label) || !nzchar(object@label)) {
            return("'label' must be a single non-empty character value")
        }
        if (length(object@meanval) != 1L || !is.finite(object@meanval)) {
            return("'meanval' must be a single finite number")
        }
        if (length(object@cost) != 1L || !is.finite(object@cost) || object@cost < 0) {
            return("'cost' must be a single non-negative finite number")
        }
        if (length(object@priceStart) != 1L || !is.finite(object@priceStart) || object@priceStart < 0) {
            return("'priceStart' must be a single non-negative finite number")
        }
        TRUE
    }
)

#' Define a new single-product entrant firm
#'
#' @param label A unique product label for the entrant.
#' @param meanval The entrant's mean valuation.
#' @param cost The entrant's constant marginal cost.
#' @param priceStart A starting price for the entrant.
#' @param ... Additional entrant characteristics required by the model.
#'   Supply \code{nest} for a nested model and \code{capacity} for
#'   capacity-constrained Logit. In supported bargaining models,
#'   \code{bargpower} sets buyer bargaining power (default 0.5).
#' @return An \code{Entrant} object.
#' @export
entrant <- function(label, meanval, cost, priceStart, ...) {
    new("Entrant",
        label = as.character(label), meanval = as.numeric(meanval),
        cost = as.numeric(cost), priceStart = as.numeric(priceStart),
        extras = list(...)
    )
}

.normalize_entry_field <- function(entry) {
    if (is.null(entry)) return(NULL)
    if (methods::is(entry, "Entrant")) return(list(entry))
    if (is.list(entry) && length(entry) &&
        all(vapply(entry, methods::is, logical(1), "Entrant"))) {
        return(entry)
    }
    stop("'entry' must be an Entrant object or a list of Entrant objects")
}

.validate_entry_labels <- function(entrants) {
    if (is.null(entrants)) return(invisible(NULL))
    labels <- vapply(entrants, function(e) e@label, character(1))
    if (anyDuplicated(labels)) {
        stop("'entry' contains duplicate entrant labels: ",
             paste(unique(labels[duplicated(labels)]), collapse = ", "))
    }
    invisible(entrants)
}

.validate_quality_field <- function(quality) {
    if (is.null(quality)) return(invisible(NULL))
    if (!is.numeric(quality) || is.null(names(quality)) || any(!nzchar(names(quality)))) {
        stop("'quality' must be a named numeric vector (product label = proportional change)")
    }
    if (any(!is.finite(quality) | quality <= -1)) {
        stop("'quality' values must be finite and greater than -1")
    }
    if (anyDuplicated(names(quality))) {
        stop("'quality' contains duplicate product labels")
    }
    invisible(quality)
}

.build_step <- function(ownership = NULL, costs = NULL, exit = NULL,
                        capacity = NULL, tariff = NULL, quota = NULL,
                        bargaining = NULL, leader = NULL, products = NULL,
                        quality = NULL, entry = NULL, core = NULL) {
    entry <- .normalize_entry_field(entry)
    .validate_entry_labels(entry)
    .validate_quality_field(quality)
    changes <- Filter(Negate(is.null), list(
        ownership = ownership, costs = costs, exit = exit,
        capacity = capacity, tariff = tariff, quota = quota,
        bargaining = bargaining, leader = leader, products = products,
        quality = quality, entry = entry, core = core
    ))
    new("CounterfactualStep", changes = changes)
}

#' Define a post-calibration economic counterfactual
#'
#' Describe the conditions under which firms will compete after the
#' proposed change. For example, put an acquisition and a cost saving
#' in the same call if both are in effect when firms choose prices. Pass
#' the proposal and the fitted baseline to \code{\link{simulate}}. To
#' allow firms to adjust after the acquisition and again after the saving
#' takes effect, add the saving with \code{\link{add_step}}.
#' @param ownership Post-counterfactual ownership.
#' @param costs Post-counterfactual marginal-cost changes. Constant-cost
#'   Bertrand-family models apply these to their retained structural cost
#'   primitives; second-score Logit uses its legacy additive cost-level
#'   convention.
#' @param exit Products to remove, or a logical active-product vector.
#' @param capacity Post-counterfactual capacities.
#' @param tariff A tariff change, unsupported by antitrust models.
#' @param quota A quota change, unsupported by antitrust models.
#' @param bargaining Post-counterfactual bargaining parameters.
#' @param leader Post-counterfactual leader indicators for Stackelberg models.
#' @param products Post-counterfactual product structure for Stackelberg models.
#' @param quality A named numeric vector of proportional changes to product
#'   attractiveness, keyed by product label. For Logit demand this is a
#'   proportional choice-weight change, represented as
#'   \code{meanval_new <- meanval_current + log1p(quality)}; CES retains its
#'   multiplicative mean-value convention.
#' @param entry An \code{Entrant} object, or a list of \code{Entrant} objects, each
#'   describing a new single-product firm to add to the market.
#' @param core Core-firm IDs for downstream native coordination games;
#'   unsupported by ordinary antitrust fits.
#' @param ... Reserved; model specification fields are rejected.
#' @return A \code{Counterfactual} object with exactly one \code{CounterfactualStep}.
#' @examples
#' # Use a synthetic baseline with two multiproduct firms and an anchor firm.
#' fit <- synthetic_market("logit", "bertrand", n_firms = 2, n_products = 2,
#'   shares = c(.2, .1, .15, .25, .3), costs = c(40, 50, 60, 70, 80),
#'   reference_margin = .2, seed = 7)
#' # Solve the cost saving and quality improvement simultaneously.
#' quality <- setNames(.08, fit@model@labels[2])
#' scenario <- counterfactual(costs = c(-.05, -.05, 0, 0, 0), quality = quality)
#' calcPriceDelta(simulate(fit, scenario), levels = TRUE)
#' @export
counterfactual <- function(ownership = NULL, costs = NULL, exit = NULL,
                           capacity = NULL, tariff = NULL, quota = NULL,
                           bargaining = NULL, leader = NULL, products = NULL,
                           quality = NULL, entry = NULL, core = NULL, ...) {
    extras <- list(...)
    if (length(extras)) {
        stop("counterfactual() accepts economic-environment fields only; use update() or respecify() for model specification changes")
    }
    step <- .build_step(
        ownership = ownership, costs = costs, exit = exit,
        capacity = capacity, tariff = tariff, quota = quota,
        bargaining = bargaining, leader = leader, products = products,
        quality = quality, entry = entry, core = core
    )
    new("Counterfactual", steps = list(step))
}

#' Append a sequential counterfactual step
#'
#' Append changes that will take effect after the existing steps have been
#' solved. For example, add a cost saving to a merger proposal when prices
#' should adjust first under the new ownership and then under the lower
#' cost. All changes supplied in one call take effect together.
#' @param object A \code{Counterfactual} object.
#' @param ownership Post-counterfactual ownership.
#' @param costs Post-counterfactual marginal-cost changes. Constant-cost
#'   Bertrand-family models apply these to their retained structural cost
#'   primitives; second-score Logit uses its legacy additive cost-level
#'   convention.
#' @param exit Products to remove, or a logical active-product vector.
#' @param capacity Post-counterfactual capacities.
#' @param tariff A tariff change, unsupported by antitrust models.
#' @param quota A quota change, unsupported by antitrust models.
#' @param bargaining Post-counterfactual bargaining parameters.
#' @param leader Post-counterfactual leader indicators for Stackelberg models.
#' @param products Post-counterfactual product structure for Stackelberg models.
#' @param quality A named numeric vector of proportional changes to product
#'   attractiveness, keyed by product label. Logit applies an additive
#'   \code{log1p(quality)} utility shift; CES applies a multiplicative change.
#' @param entry An \code{Entrant} object, or a list of \code{Entrant} objects.
#' @param core Core-firm IDs for downstream native coordination games;
#'   unsupported by ordinary antitrust fits.
#' @param ... Reserved; model specification fields are rejected.
#' @return A \code{Counterfactual} object with the new step appended.
#' @export
setGeneric("add_step", function(object, ...) standardGeneric("add_step"))

#' @rdname add_step
#' @export
setMethod("add_step", "Counterfactual", function(object, ownership = NULL,
                                                  costs = NULL, exit = NULL,
                                                  capacity = NULL, tariff = NULL,
                                                  quota = NULL, bargaining = NULL,
                                                  leader = NULL, products = NULL,
                                                  quality = NULL, entry = NULL, core = NULL, ...) {
    extras <- list(...)
    if (length(extras)) {
        stop("add_step() accepts economic-environment fields only; use update() or respecify() for model specification changes")
    }
    step <- .build_step(
        ownership = ownership, costs = costs, exit = exit,
        capacity = capacity, tariff = tariff, quota = quota,
        bargaining = bargaining, leader = leader, products = products,
        quality = quality, entry = entry, core = core
    )
    object@steps <- c(object@steps, list(step))
    object
})

#' @rdname CounterfactualStep-class
#' @param object A \code{CounterfactualStep} object.
#' @export
setMethod("show", "CounterfactualStep", function(object) {
    cat("CounterfactualStep\n")
    if (length(object@changes)) {
        cat("  fields: ", paste(names(object@changes), collapse = ", "), "\n", sep = "")
    } else {
        cat("  fields: none\n")
    }
    invisible(NULL)
})

#' @rdname Counterfactual-class
#' @param object A \code{Counterfactual} object.
#' @export
setMethod("show", "Counterfactual", function(object) {
    cat("Counterfactual\n")
    cat("  steps: ", length(object@steps), "\n", sep = "")
    for (i in seq_along(object@steps)) {
        fields <- names(object@steps[[i]]@changes)
        cat("    [", i, "] ", if (length(fields)) paste(fields, collapse = ", ") else "(none)", "\n", sep = "")
    }
    invisible(NULL)
})

#' @rdname Entrant-class
#' @param object An \code{Entrant} object.
#' @export
setMethod("show", "Entrant", function(object) {
    cat("Entrant '", object@label, "'\n", sep = "")
    cat("  meanval: ", object@meanval, "\n", sep = "")
    cat("  cost: ", object@cost, "\n", sep = "")
    cat("  priceStart: ", object@priceStart, "\n", sep = "")
    invisible(NULL)
})

#' Combine non-conflicting counterfactual changes into one simultaneous step
#'
#' \code{combine_counterfactuals()} merges the single steps of several one-step
#' \code{Counterfactual} objects into one simultaneous \code{CounterfactualStep},
#' erroring if any field is supplied with conflicting values. Combining
#' multi-step \code{Counterfactual} objects is ambiguous and is rejected
#' explicitly; use \code{add_step()} to sequence changes instead.
#'
#' @param ... \code{Counterfactual} objects, each with exactly one step.
#' @return A one-step \code{Counterfactual}.
#' @export
combine_counterfactuals <- function(...) {
    objects <- list(...)
    if (!length(objects) || !all(vapply(objects, methods::is, logical(1), "Counterfactual"))) {
        stop("all arguments must be Counterfactual objects")
    }
    if (any(vapply(objects, function(object) length(object@steps) != 1L, logical(1)))) {
        stop("combine_counterfactuals() only combines single-step Counterfactual objects; use add_step() to sequence multi-step Counterfactuals")
    }
    result <- list()
    for (object in objects) {
        step_changes <- object@steps[[1L]]@changes
        for (name in names(step_changes)) {
            if (!is.null(result[[name]]) &&
                !isTRUE(all.equal(result[[name]], step_changes[[name]]))) {
                stop("conflicting values supplied for counterfactual field '", name, "'")
            }
            result[[name]] <- step_changes[[name]]
        }
    }
    new("Counterfactual", steps = list(new("CounterfactualStep", changes = result)))
}

.counterfactual_subset <- function(exit, n, labels = NULL) {
    if (is.null(exit)) return(rep(TRUE, n))
    if (is.logical(exit)) {
        if (length(exit) != n) stop("'exit' must be a length-k logical vector")
        return(exit)
    }
    if (is.character(exit)) {
        if (is.null(labels) || any(!exit %in% labels)) {
            stop("character 'exit' values must match fitted product labels")
        }
        exit <- match(exit, labels)
    }
    if (!is.numeric(exit) || anyNA(exit) || any(exit < 1) ||
        any(exit > n) || any(exit != as.integer(exit))) {
        stop("'exit' must contain valid product indices or labels")
    }
    active <- rep(TRUE, n)
    active[as.integer(exit)] <- FALSE
    active
}

.validate_counterfactual_spec_step <- function(step, spec) {
    capabilities <- .model_counterfactual_capabilities(spec)
    unsupported <- names(step@changes)[!vapply(names(step@changes), function(name) {
        isTRUE(capabilities[[name]])
    }, logical(1))]
    if (length(unsupported)) {
        stop("model '", spec$id, "' does not support counterfactual field(s): ",
             paste(unsupported, collapse = ", "))
    }
    invisible(step)
}

.validate_counterfactual_spec <- function(cf, spec) {
    for (step in cf@steps) .validate_counterfactual_spec_step(step, spec)
    invisible(cf)
}

## Resolve a possibly-named change vector (quality, costs, ...) against the
## model's current active product labels.  Named vectors are validated
## against the currently-active (non-exited) labels and expanded to a
## full-length vector filled with `default` for untouched products;
## unnamed vectors are returned as-is, preserving today's positional,
## fixed-dimension behavior.
.resolve_named_shock <- function(values, labels, subset, field_name, default = 0) {
    if (is.null(names(values)) || any(!nzchar(names(values)))) {
        stop("'", field_name, "' must be a named vector (product label = value) once the market has changed dimension via entry or exit")
    }
    if (anyDuplicated(names(values))) {
        stop("'", field_name, "' contains duplicate product labels")
    }
    unknown <- setdiff(names(values), labels)
    if (length(unknown)) {
        stop("'", field_name, "' references unknown product label(s): ",
             paste(unknown, collapse = ", "))
    }
    active_labels <- labels[subset]
    exited <- setdiff(names(values), active_labels)
    if (length(exited)) {
        stop("'", field_name, "' references product(s) that are not active (exited or not yet entered): ",
             paste(exited, collapse = ", "))
    }
    full <- stats::setNames(rep(default, length(labels)), labels)
    full[names(values)] <- values
    full
}

.counterfactual_attach <- function(result, fit, cf) {
    attr(result, "counterfactual") <- list(
        model_spec = fit@spec,
        fields = cf
    )
    result
}
