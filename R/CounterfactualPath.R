#' Inspect equilibria along a sequence of market changes
#'
#' A \code{CounterfactualPath} records the initial market and the equilibrium
#' after each step. If firms merge today and realize a cost saving later,
#' \code{result_at(path, 1)} retrieves the market after the merger and
#' \code{final_result(path)} retrieves it after the saving. Pass either
#' result to the usual economic methods, or pass the path itself to
#' \code{\link{simulate}} to study a further change.
#' @aliases CounterfactualPath
#' @slot initial The market model before the first step.
#' @slot steps The ordered \code{CounterfactualStep} objects that were solved.
#' @slot results The solved models in the same order as the steps.
#' @slot diagnostics Information used to continue the simulation.
#' @param path A \code{CounterfactualPath} returned by
#'   \code{\link{simulate}} for a sequence of changes.
#' @param i The step to inspect. The first step is numbered 1.
#' @return \code{result_at()} and \code{final_result()} return the solved
#'   model for the selected step, for example a \code{Logit} or
#'   \code{Cournot} object. To measure the effect of a step, compare its
#'   post-change outcome with the preceding step's post-change outcome
#'   (or the original fit for the first step). This matters for entry or
#'   a quality change, which can alter demand in the returned model.
#' @examples
#' fit <- specify("logit", "bertrand", prices = c(2, 2.2), ownerPre = c("A", "B"),
#'   parameters = list(alpha = -1, meanval = c(2.3, 2.4)))
#' merger <- counterfactual(ownership = c("A", "A"))
#' path <- simulate(fit, add_step(merger, costs = c(0, -.10)))
#' rbind(after_merger = calcPrices(result_at(path, 1), preMerger = FALSE),
#'       after_saving = calcPrices(final_result(path), preMerger = FALSE))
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

#' @rdname CounterfactualPath-class
#' @export
setGeneric("final_result", function(path) standardGeneric("final_result"))

#' @rdname CounterfactualPath-class
#' @export
setMethod("final_result", "CounterfactualPath", function(path) {
    n <- length(path@results)
    if (n == 0L) stop("'path' contains no results")
    path@results[[n]]
})

#' @rdname CounterfactualPath-class
#' @export
setGeneric("result_at", function(path, i) standardGeneric("result_at"))

#' @rdname CounterfactualPath-class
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
