#' @name antitrust-package
#' @aliases antitrust
#' @docType package
#' @title \packageTitle{antitrust}
#' @description \packageDescription{antitrust}
#'
#' @details Choose a complete demand, conduct and variant with
#' \code{\link{supportedModels}}.
#' Use \code{\link{calibrate}} for observed-market calibration or
#' \code{\link{specify}} when structural parameters are supplied, then
#' \code{\link{counterfactual}} and \code{\link{simulate}} for a scenario.
#' Start with \code{vignette("Workflow", package = "antitrust")} for a
#' merger workflow, then \code{vignette("Models", package = "antitrust")}
#' for economic assumptions. Package authors can use
#' \code{vignette("Architecture", package = "antitrust")} for fitted objects,
#' dispatch, and extension boundaries.
#' Direct model constructors remain available as compatibility and convenience
#' interfaces. \code{\link{sim}} accepts supplied demand parameters.
#' Use \code{\link{update.AntitrustFit}} to recalibrate an observed fit,
#' \code{\link{respecify}} for a registered translation, and
#' \code{\link{add_step}} for sequential changes.
#'
#' Inspect the fitted model using \code{\link{calcDiagnostics}}.
#' Inspect a simulation with \code{\link{calcPriceDelta}},
#' \code{\link{calcShares}}, \code{\link{elast}}, \code{\link{diversion}}
#' and \code{\link{CV}}. Concentration and unilateral-effects tools include
#' \code{\link{HHI}}, \code{\link{HypoMonTest}},
#' \code{\link{cmcr.bertrand}} and \code{\link{cmcr.cournot}}.
#'
#' Companion packages cover vertical bargaining (\pkg{vertical}),
#' price leadership and repeated games (\pkg{coordination}), tariffs
#' and quotas (\pkg{trade}), financial structure (\pkg{financial}),
#' posterior simulation (\pkg{antitrustBayes}), and a graphical
#' interface (\pkg{competitiontoolbox}).
#'
#' \packageDESCRIPTION{antitrust}
#' \packageIndices{antitrust}
#' @author \packageAuthor{antitrust}
#' Maintainer: \packageMaintainer{antitrust}
#' @examples
#' fit <- calibrate("logit", "bertrand", prices = c(2, 2.2, 2.5),
#'   shares = c(.35, .25, .20), margins = c(.40, .35, .30),
#'   ownerPre = c("A", "B", "C"), insideSize = 100)
#' result <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' result@pricePost
#' @include Antitrust_Shiny.R
NULL
