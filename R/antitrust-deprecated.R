#' @title Deprecated functions in package \pkg{antitrust}.
#' @description Compatibility and migration notices for retired interfaces.
#'   \code{\link{vertical.barg}} raises a migration error.
#'   Grim-trigger analysis now uses
#'   \code{coordination::calcProducerSurplusGrimTrigger()}.
#' @name antitrust-deprecated
#' @keywords internal
NULL

#' Vertical bargaining moved to the vertical package
#'
#' @param ... Ignored.
#' @return This function does not return; it raises a migration error.
#' @export
vertical.barg <- function(...) {
  .Defunct("vertical.barg", package = "vertical",
           msg = "vertical bargaining economics moved to vertical::vertical.barg().")
}
