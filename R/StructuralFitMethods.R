#' Print a calibrated structural model
#'
#' Display the demand system, conduct assumption and underlying model class
#' so the reader can tell which fit a simulation will use. The displayed
#' route identifies whether its parameters came from calibration,
#' specification or translation. Printing reads the stored fit.
#' @param object An \code{AntitrustFit}.
#' @return \code{object}, invisibly.
#' @export
setMethod("show", "AntitrustFit", function(object) {
    spec <- object@spec
    cat("<AntitrustFit>\n")
    cat("  demand:  ", spec$demand, "\n", sep = "")
    cat("  conduct: ", spec$conduct, "\n", sep = "")
    cat("  variant: ", spec$variant, "\n", sep = "")
    cat("  model:   ", class(object@model)[[1]], "\n", sep = "")
    route <- object@diagnostics$route
    cat("  route:   ", if (is.null(route)) "calibrate" else route, "\n", sep = "")
    status <- object@diagnostics$status
    if (!is.null(status)) cat("  status:  ", status, "\n", sep = "")
    invisible(object)
})


#' Summarize a calibrated structural model
#'
#' Returns the stored specification, model class, and diagnostics of an
#' \code{AntitrustFit} without recomputing anything.
#'
#' @param object An \code{AntitrustFit}.
#' @param ... Currently unused.
#' @return A list with \code{spec}, \code{model_class}, and \code{diagnostics} elements.
#' @export
setMethod("summary", "AntitrustFit", function(object, ...) {
    list(
        spec = object@spec,
        model_class = class(object@model)[[1]],
        diagnostics = object@diagnostics
    )
})


#' @rdname respecify
#' @export
setMethod("respecify", "StructuralFit", function(object, ...) {
    stop("no respecify() method is defined for objects of class '",
         class(object)[[1]], "'.")
})


#' @rdname simulate
#' @export
setMethod("simulate", "StructuralFit", function(object, ...) {
    stop("no simulate() method is defined for objects of class '",
         class(object)[[1]], "'.")
})


#' @rdname Diagnostics-Methods
#' @export
setMethod("calcDiagnostics", "AntitrustFit", function(object, ...) {
    calcDiagnostics(object@model, ...)
})

.require_fit_baseline <- function(preMerger) {
    if (!isTRUE(preMerger)) {
        stop("An AntitrustFit describes the baseline market (preMerger = TRUE). ",
             "For a post-merger result, call simulate(fit, counterfactual(...)) ",
             "and use the solved model.", call. = FALSE)
    }
}

#' @rdname Prices-Methods
#' @export
setMethod("calcPrices", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcPrices(object@model, preMerger = TRUE, ...)
})

#' @rdname Margins-Methods
#' @param ... Arguments passed to the fitted market's model-specific method.
#' @export
setMethod("calcMargins", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcMargins(object@model, preMerger = TRUE, ...)
})

#' @rdname Cost-Methods
#' @param ... Arguments passed to the fitted market's model-specific method.
#' @export
setMethod("calcMC", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcMC(object@model, preMerger = TRUE, ...)
})

#' @rdname Output-Methods
#' @export
setMethod("calcShares", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcShares(object@model, preMerger = TRUE, ...)
})

#' @rdname Output-Methods
#' @export
setMethod("calcQuantities", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcQuantities(object@model, preMerger = TRUE, ...)
})

#' @rdname Output-Methods
#' @export
setMethod("calcRevenues", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcRevenues(object@model, preMerger = TRUE, ...)
})

#' @rdname PS-methods
#' @param ... Arguments passed to the fitted market's model-specific method.
#' @export
setMethod("calcProducerSurplus", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    calcProducerSurplus(object@model, preMerger = TRUE, ...)
})

#' @rdname Elast-Methods
#' @param ... Arguments passed to the fitted market's model-specific method.
#' @export
setMethod("elast", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    elast(object@model, preMerger = TRUE, ...)
})

#' @rdname Diversion-Methods
#' @param ... Arguments passed to the fitted market's model-specific method.
#' @export
setMethod("diversion", "AntitrustFit", function(object, preMerger = TRUE, ...) {
    .require_fit_baseline(preMerger)
    diversion(object@model, preMerger = TRUE, ...)
})

.fit_requires_counterfactual <- function(method) {
    stop(method, "() requires a counterfactual. ",
         "Call simulate(fit, counterfactual(...)) and use the solved model.",
         call. = FALSE)
}

#' @rdname PriceDelta-Methods
#' @export
setMethod("calcPriceDelta", "AntitrustFit", function(object, ...) {
    .fit_requires_counterfactual("calcPriceDelta")
})

#' @rdname CV-Methods
#' @export
setMethod("CV", "AntitrustFit", function(object, ...) {
    .fit_requires_counterfactual("CV")
})

#' @rdname UPP-Methods
#' @param ... Additional arguments supplied to the generic.
#' @export
setMethod("upp", "AntitrustFit", function(object, ...) {
    .fit_requires_counterfactual("upp")
})

#' @rdname CMCR-Methods
#' @export
setMethod("cmcr", "AntitrustFit", function(object, ...) {
    .fit_requires_counterfactual("cmcr")
})
