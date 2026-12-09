#' Inspect equilibria along a sequence of market changes
#'
#' A \code{CounterfactualPath} records the initial market and the equilibrium
#' after each step. If firms merge today and realize a cost saving later,
#' \code{result_at(path, 1)} retrieves the market after the merger and
#' \code{final_result(path)} retrieves it after the saving. Pass either
#' result to the usual economic methods, use the path methods to compare
#' all steps, or pass the path itself to \code{\link{simulate}} to study a
#' further change.
#' @aliases CounterfactualPath
#' @slot initial The market model before the first step.
#' @slot steps The ordered \code{CounterfactualStep} objects that were solved.
#' @slot results The solved models in the same order as the steps.
#' @slot diagnostics Information used to continue the simulation.
#' @param path A \code{CounterfactualPath} returned by
#'   \code{\link{simulate}} for a sequence of changes.
#' @param i The step to inspect, by its integer index or a unique step
#'   label. The first step is numbered 1.
#' @param ... Arguments forwarded to the CV method for each step.
#' @return \code{result_at()} and \code{final_result()} return the solved
#'   model for the selected step, for example a \code{Logit} or
#'   \code{Cournot} object. To measure the effect of a step, compare its
#'   post-change outcome with the preceding step's post-change outcome
#'   (or the original fit for the first step). This matters for entry or
#'   a quality change, which can alter demand in the returned model.
#'   \code{calcPrices()} returns a matrix with one row per product and one
#'   column per equilibrium. Column \code{"0"} is the original baseline.
#'   An absent product has price \code{NA}. The stored conditional winning
#'   prices are used for antitrust capacity auctions.
#'   \code{CV()} returns the compensation reported for each step by its
#'   solved model, in that model's units and under its conventions for
#'   changes such as quality. Compensation for multiple homogeneous markets
#'   is summed. Step labels name the entries where supplied, otherwise the
#'   step numbers do. Suffixes distinguish duplicate names and preserve
#'   \code{"0"} for the baseline. Unavailable compensation is \code{NA}.
#'   \code{summary()} returns step number, label, change fields, number of
#'   active products, compensation and change in total producer surplus.
#'   For antitrust models, producer surplus is compared with the previous
#'   solved equilibrium, or with the original baseline for the first step.
#' @examples
#' fit <- specify("logit", "bertrand", prices = c(2, 2.2), ownerPre = c("A", "B"),
#'   parameters = list(alpha = -1, meanval = c(2.3, 2.4)))
#' merger <- counterfactual(ownership = c(Prod2 = "A"), label = "Merger")
#' proposal <- add_step(merger, costs = c(Prod2 = -.10), label = "Saving")
#' path <- simulate(fit, proposal)
#' summary(path)
#' calcPrices(path)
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
    if (is.character(i) && length(i) == 1L && !is.na(i)) {
        index <- which(vapply(path@steps, .step_label, character(1)) == i)
        if (!length(index)) stop("unknown step label '", i, "'")
        if (length(index) > 1L) stop("step label '", i, "' is ambiguous; use its numeric index")
        return(path@results[[index]])
    }
    if (length(i) != 1L || !is.numeric(i) || is.na(i) || i < 1 || i > n || i != as.integer(i)) {
        stop("'i' must be a step label or a single valid step index between 1 and ", n)
    }
    path@results[[as.integer(i)]]
})

#' @rdname CounterfactualPath-class
#' @param object A \code{CounterfactualPath} object.
#' @export
setMethod("show", "CounterfactualPath", function(object) {
    cat("CounterfactualPath\n")
    .show_steps(object@steps)
    invisible(NULL)
})

.path_step_names <- function(object) {
    labels <- vapply(object@steps, .step_label, character(1))
    named <- which(!is.na(labels))
    numbered <- which(is.na(labels))
    labels[c(named, numbered)] <- make.unique(c("0", labels[named], as.character(numbered)))[-1L]
    labels
}

.path_market <- function(result) {
    if (methods::is(result, "Antitrust")) return(result)
    if (.hasSlot(result, "model") && methods::is(result@model, "Antitrust")) {
        return(result@model)
    }
    NULL
}

.path_active <- function(market, preMerger) {
    if (methods::is(market, "Cournot")) {
        products <- if (preMerger) market@productsPre else market@productsPost
        return(colSums(products) > 0L)
    }
    if (.hasSlot(market, "subset")) {
        active <- if (preMerger) attr(market, "antitrust_subset_pre", exact = TRUE)
        if (is.null(active)) active <- market@subset
        if (length(active) == length(market@labels)) return(active)
    }
    price <- if (preMerger) market@pricePre else market@pricePost
    !is.na(price)
}

.path_prices <- function(result, preMerger = FALSE) {
    market <- .path_market(result)
    prices <- if (methods::is(result, "Antitrust")) {
        if (preMerger) result@pricePre else result@pricePost
    } else calcPrices(result, preMerger = preMerger)
    if (!is.numeric(prices) || !is.null(dim(prices))) {
        stop("calcPrices() for this path requires a single vector of prices per step")
    }
    labels <- names(prices)
    if (!is.null(market)) {
        labels <- if (methods::is(market, "Cournot")) market@labels[[2L]] else market@labels
        active <- .path_active(market, preMerger)
        if (length(active) == length(prices)) prices[!active] <- NA_real_
    }
    if (length(labels) != length(prices) || anyNA(labels) || any(!nzchar(labels)) ||
        anyDuplicated(labels)) {
        stop("calcPrices() for a path requires a unique product label for every price")
    }
    stats::setNames(prices, labels)
}

#' @rdname CounterfactualPath-class
#' @export
setMethod("calcPrices", "CounterfactualPath", function(object) {
    prices <- c(list(.path_prices(object@initial, preMerger = TRUE)),
                lapply(object@results, .path_prices))
    products <- unique(unlist(lapply(prices, names), use.names = FALSE))
    trajectory <- matrix(NA_real_, length(products), length(prices),
                         dimnames = list(products, c("0", .path_step_names(object))))
    for (i in seq_along(prices)) {
        trajectory[names(prices[[i]]), i] <- prices[[i]]
    }
    trajectory
})

.path_cv <- function(result, ...) {
    if (is.null(methods::selectMethod("CV", class(result)[[1L]], optional = TRUE)) ||
        methods::is(result, "LogLin") ||
        (methods::is(result, "Linear") && !isTRUE(all.equal(result@slopes, t(result@slopes)))) ||
        (methods::is(result, "AIDS") && anyNA(result@prices)) ||
        (methods::is(result, "CES") && is.null(result@slopes$alpha))) {
        return(NA_real_)
    }
    compensation <- CV(result, ...)
    if (is.numeric(compensation) && length(compensation)) sum(compensation) else NA_real_
}

#' @rdname CounterfactualPath-class
#' @export
setMethod("CV", "CounterfactualPath", function(object, ...) {
    stats::setNames(vapply(object@results, .path_cv, numeric(1), ...),
                    .path_step_names(object))
})

.path_surplus <- function(result, preMerger) {
    if (is.null(methods::selectMethod("calcProducerSurplus", class(result)[[1L]],
                                     optional = TRUE))) return(NA_real_)
    surplus <- unlist(calcProducerSurplus(result, preMerger = preMerger), use.names = FALSE)
    if (!is.numeric(surplus) || all(is.na(surplus))) return(NA_real_)
    sum(surplus, na.rm = TRUE)
}

#' @rdname CounterfactualPath-class
#' @export
setMethod("summary", "CounterfactualPath", function(object) {
    results <- object@results
    steps <- object@steps
    n_active <- vapply(results, function(result) {
        market <- .path_market(result)
        if (!is.null(market)) return(sum(.path_active(market, preMerger = FALSE)))
        price <- calcPrices(result, preMerger = FALSE)
        if (is.list(price)) price <- price$down
        if (is.numeric(price)) sum(!is.na(price)) else NA_integer_
    }, integer(1))
    post <- vapply(results, .path_surplus, numeric(1), preMerger = FALSE)
    fit <- object@diagnostics$fit
    pre <- if (length(results) && methods::is(object@initial, "Antitrust") &&
               (is.null(fit) || methods::is(fit, "AntitrustFit")) &&
               all(vapply(results, methods::is, logical(1), "Antitrust"))) {
        c(.path_surplus(object@initial, preMerger = TRUE), post[-length(post)])
    } else vapply(results, .path_surplus, numeric(1), preMerger = TRUE)
    data.frame(step = seq_along(steps),
               label = vapply(steps, .step_label, character(1)),
               fields = vapply(steps, function(step) paste(names(step@changes), collapse = ", "),
                               character(1)),
               n_active = n_active, cv = unname(CV(object)), ps_change = post - pre,
               row.names = NULL)
})
