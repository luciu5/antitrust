#' Convert statutory duties and buyer-price tariff fractions
#'
#' @param rate A finite numeric vector or matrix of decimal rates. Negative
#'   rates represent subsidies. Names, dimensions and dimnames are preserved.
#' @param from Source basis. Statutory rates are relative to seller receipts
#'   and must exceed -1. Buyer-price fractions must be below 1.
#' @param to Destination basis. Defaults to the other basis.
#' @return Numeric rates with the same shape as the input.
#' @details A statutory duty d corresponds to a buyer-price fraction
#'   \eqn{d/(1+d)}. The inverse is \eqn{t/(1-t)}. Policy simulations use
#'   buyer-price fractions. Convert statutory inputs once before constructing
#'   a proposal. Supplying raw rates to a proposal performs no conversion.
#' @examples
#' tariff_rate(.25)
#' tariff_rate(.20, from = "buyer_price")
#' counterfactual(tariff = tariff_rate(c(0, .25, .25)))
#' @export
tariff_rate <- function(rate, from = "statutory", to = NULL) {
    bases <- c("statutory", "buyer_price")
    valid <- function(x) is.character(x) && length(x) == 1L && x %in% bases
    if (!valid(from) || (!is.null(to) && !valid(to)))
        stop("'from' and 'to' must be 'statutory' or 'buyer_price'.")
    if (is.null(to)) to <- setdiff(bases, from)
    if (!is.numeric(rate) || is.object(rate) || !length(rate) ||
        length(dim(rate)) > 2L || any(!is.finite(rate)))
        stop("'rate' must be a nonempty finite numeric vector or matrix.")
    if (from == "statutory" && any(rate <= -1))
        stop("Statutory rates must exceed -1.")
    if (from == "buyer_price" && any(rate >= 1))
        stop("Buyer-price fractions must be below 1.")
    if (from == to) return(rate)
    result <- if (from == "statutory") rate / (1 + rate) else rate / (1 - rate)
    if (any(!is.finite(result)) || (to == "buyer_price" && any(result >= 1)) ||
        (to == "statutory" && any(result <= -1)))
        stop("Converted rate is outside the representable range.")
    result
}
