#' @title Deprecated graphical interface
#' @description \code{antitrust_shiny()} is a deprecated compatibility
#'   wrapper. Its current replacement is
#'   \code{competitiontoolbox::ct_shiny()}.
#' @name antitrust_shiny-deprecated
#' @seealso \code{\link{antitrust-deprecated}},
#'   \url{https://github.com/oligopod/competitiontoolbox}
#' @keywords internal
NULL

#' @rdname antitrust-deprecated
#' @return \code{antitrust_shiny()} issues a deprecation warning and
#'   returns its message invisibly.
#' @section \code{antitrust_shiny}:
#' Use \code{competitiontoolbox::ct_shiny()} to launch the interface.
#' See \url{https://github.com/oligopod/competitiontoolbox}.
#'
#'
#' @export
antitrust_shiny <- function() {
  .Deprecated("competitiontoolbox::ct_shiny")
}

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
