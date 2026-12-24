#' @name antitrust-package
#' @aliases antitrust
#' @title \packageTitle{antitrust}
#' @description \packageDescription{antitrust}
#'
#' @details Compare a horizontal merger with alternatives such as product
#' entry, exit, repositioning or a change in marginal cost. For example,
#' hold ownership fixed after a merger and vary the attractiveness of
#' a rival product to see how buyers respond. The analyst specifies
#' these changes. The model solves for the resulting market outcomes.
#' Use \code{\link{supportedModels}} to check which changes each model supports.
#'
#' With observed prices, shares and margins, use \code{\link{calibrate}} to
#' fit the baseline market. With demand parameters from another source, use
#' \code{\link{specify}}. The resulting fit can be used to compare a merger
#' with and without marginal cost savings. Describe each proposal with
#' \code{\link{counterfactual}} and solve it with \code{\link{simulate}}.
#' The direct constructors, such as \code{\link{logit}}, also fit and
#' simulate a merger in one call, and \code{\link{sim}} takes supplied
#' demand parameters.
#'
#' The worked example in \code{vignette("Workflow", package = "antitrust")}
#' follows a retail merger from observed margins through simulated prices
#' and consumer welfare. It also shows how to migrate an existing script.
#' \code{vignette("Models", package = "antitrust")} explains the
#' economic assumptions, and \code{vignette("Architecture", package = "antitrust")}
#' describes the fitted objects and the methods an extension must supply.
#' Use \code{vignette("MonteCarlo", package = "antitrust")} to simulate synthetic markets.
#'
#' If the available evidence does not support a full simulation, the package
#' can still help assess the incentive to raise prices. See
#' \code{\link{cmcr.bertrand}} and \code{\link{cmcr.cournot}} for the cost
#' reductions that would offset a merger, \code{\link{HHI}} for concentration
#' and \code{\link{HypoMonTest}} for market definition. Companion packages
#' cover vertical bargaining (\pkg{vertical}), coordinated effects
#' (\pkg{coordination}), tariffs and quotas (\pkg{trade}), financial structure
#' (\pkg{financial}), Bayesian analysis (\pkg{antitrustBayes}) and the
#' graphical interface (\pkg{competitiontoolbox}).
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
#' calcPrices(result, preMerger = FALSE)
"_PACKAGE"
