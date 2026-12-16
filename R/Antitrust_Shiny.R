#' @title Retired Shiny launcher
#' @description This function issues a deprecation warning and returns invisibly.
#' @details Install the separate competitiontoolbox package and call
#'   \code{competitiontoolbox::ct_shiny()} to launch the interface.
#' @name antitrust_shiny-deprecated
#' @seealso \code{\link{antitrust-deprecated}}
#' @keywords internal
NULL

#' @rdname antitrust-deprecated
#' @section \code{antitrust_shiny}:
#' For \code{antitrust_shiny}, use \code{competitiontoolbox::ct_shiny()}.
#' @export
antitrust_shiny <- function() {
  .Deprecated("competitiontoolbox::ct_shiny")
  invisible(NULL)
}
