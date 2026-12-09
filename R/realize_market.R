#' Realize a synthetic market under a model-specific specification
#'
#' Apply a model's demand and conduct assumptions to a synthetic market
#' design. The method determines which primitives can be recovered from the
#' design and reports how closely the resulting market satisfies the
#' equilibrium equations.
#' @aliases realize_market.default
#' @param market A \code{SyntheticMarket} object.
#' @param spec A model-specific specification or lightweight model descriptor.
#' @param ... Additional model-specific arguments.
#' @return A model-specific realized market or fit object.
#'   The default method raises an error when there is no registered adapter.
#' @export
realize_market <- function(market, spec, ...) UseMethod("realize_market")

#' @export
realize_market.default <- function(market, spec, ...) {
    stop("no model-specific realization adapter is registered for this object")
}
