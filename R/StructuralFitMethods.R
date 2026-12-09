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
