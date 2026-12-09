#' The realized sequence of states from a multi-step Counterfactual
#'
#' A \code{CounterfactualPath} keeps the initial market, the changes
#' applied at each step and the resulting equilibria. For example, a merger
#' followed by a cost saving produces two results. Use \code{\link{result_at}}
#' to inspect prices immediately after the merger and \code{\link{final_result}}
#' to inspect prices after both changes. The stored state also allows another
#' step to be simulated from the last equilibrium.
#' @slot initial The originally calibrated legacy S4 model state.
#' @slot steps The ordered \code{CounterfactualStep} objects that were solved.
#' @slot results The legacy S4 result after each step, in order.
#' @slot diagnostics Bookkeeping needed to resume simulation from this path.
#' @export
#' @exportClass CounterfactualPath
setClass(
    "CounterfactualPath",
    representation(
        initial = "ANY",
        steps = "list",
        results = "list",
        diagnostics = "list"
    ),
    prototype = prototype(steps = list(), results = list(), diagnostics = list())
)

#' The final solved legacy S4 result of a CounterfactualPath
#'
#' @param path A \code{CounterfactualPath} object.
#' @return The legacy S4 result after the last step.
#' @export
setGeneric("final_result", function(path) standardGeneric("final_result"))

#' @rdname final_result
#' @export
setMethod("final_result", "CounterfactualPath", function(path) {
    n <- length(path@results)
    if (n == 0L) stop("'path' contains no results")
    path@results[[n]]
})

#' The legacy S4 result at a given step of a CounterfactualPath
#'
#' @param path A \code{CounterfactualPath} object.
#' @param i A single step index.
#' @return The legacy S4 result after step \code{i}.
#' @export
setGeneric("result_at", function(path, i) standardGeneric("result_at"))

#' @rdname result_at
#' @export
setMethod("result_at", "CounterfactualPath", function(path, i) {
    n <- length(path@results)
    if (length(i) != 1L || !is.numeric(i) || is.na(i) || i < 1 || i > n || i != as.integer(i)) {
        stop("'i' must be a single valid step index between 1 and ", n)
    }
    path@results[[as.integer(i)]]
})

#' @rdname CounterfactualPath-class
#' @param object A \code{CounterfactualPath} object.
#' @export
setMethod("show", "CounterfactualPath", function(object) {
    cat("CounterfactualPath\n")
    cat("  steps: ", length(object@steps), "\n", sep = "")
    for (i in seq_along(object@steps)) {
        fields <- names(object@steps[[i]]@changes)
        cat("    [", i, "] ", if (length(fields)) paste(fields, collapse = ", ") else "(none)", "\n", sep = "")
    }
    invisible(NULL)
})
