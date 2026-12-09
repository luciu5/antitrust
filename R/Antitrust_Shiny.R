
#' @title Deprecated graphical interface
#' @description \code{antitrust_shiny()} is a deprecated compatibility
#'   wrapper. Its current replacement is
#'   \code{competitiontoolbox::ct_shiny()}.
#' @name antitrust_shiny-deprecated
#' @seealso \code{\link{antitrust-deprecated}},
#'   \url{https://github.com/luciu5/competitiontoolbox}
#' @keywords internal
NULL

#' @rdname antitrust-deprecated
#' @return \code{antitrust_shiny()} issues a deprecation warning and
#'   returns its message invisibly.
#' @section \code{antitrust_shiny}:
#' Use \code{competitiontoolbox::ct_shiny()} to launch the interface.
#' See \url{https://github.com/luciu5/competitiontoolbox}.
#'
#'
#' @export
antitrust_shiny <- function() {
  .Deprecated("competitiontoolbox::ct_shiny")
  # requireNamespace("rhandsontable")
  # shiny::runApp(system.file('antitrust_shiny', package='antitrust'))
}

