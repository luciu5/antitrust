#' @title Methods for Calculating Diagnostics
#' @name Diagnostics-Methods
#' @docType methods
#'
#' @aliases calcDiagnostics calcDiagnostics,ANY-method calcDiagnostics,Bertrand-method calcDiagnostics,Cournot-method calcDiagnostics,AntitrustFit-method
#' @description Compare pre-merger prices, shares, margins and market
#'   elasticity with their fitted values where observations are available.
#'   The Bertrand table reports 100 times one minus the observed value
#'   divided by the fitted value, so zero denotes an exact match. For
#'   shares, both sets of values are first expressed as fractions of
#'   inside sales. CES uses expenditure shares. Unobserved CES shares
#'   give missing discrepancies. The table measures discrepancies in calibration. An
#'   equilibrium solver residual answers a separate question about whether
#'   prices satisfy the model's optimality conditions.
#' @param object An instance of one of the classes listed above.
#' @param labels A length-k vector of product labels. Default is object@labels.
#' @param ... Passed to the underlying model's \code{calcDiagnostics} method.
#'
#' @details \code{calcDiagnostics(fit)} dispatches through an
#'   \code{AntitrustFit} to its economic model. \code{summary(fit)}
#'   describes stored fit and calibration diagnostics, including
#'   route-specific checks. Some fitted classes specialize the output.
#' @return A data frame of percentage discrepancies. For differentiated
#'   Bertrand, each row represents a product and the columns compare prices,
#'   inside shares, margins and market elasticity. Missing observations
#'   yield missing comparisons. Monopolistic competition adds a
#'   \code{"moncom"} attribute with diagnostics specific to its pricing rule.
#' @seealso For a comparison with \code{\link{checkEquilibrium}}, see \dQuote{Calibration fit and diversion} in \code{vignette("Workflow", package = "antitrust")}.
#' \code{\link{calibrate}}, \code{\link{summary-methods}},
#'   \code{\link{profileBLP}}
#' @examples
#' fit <- calibrate("logit", "bertrand",
#'   prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
#'   margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
#'   insideSize = 100)
#' # Zero denotes an exact match to the observed margin.
#' calcDiagnostics(fit)[, "Margins", drop = FALSE]
#' @include CVMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "calcDiagnostics",
  def=function(object,...){standardGeneric("calcDiagnostics")}
)

#'@rdname Diagnostics-Methods
#'@export
setMethod(
  f= "calcDiagnostics",
  signature= "Bertrand",
  definition=function(object,labels=object@labels){

    obsPrices <- object@prices
    obsShares <- object@shares
    obsShares <- obsShares/sum(obsShares,na.rm=TRUE)
    obsMargins <- object@margins
    obsElast <- object@mktElast

    prePrices <- unname(drop(object@pricePre))
    preMargins <- drop(calcMargins(object, preMerger=TRUE))
    preShares <- if (methods::is(object, "CES")) {
      observed <- attr(object, "antitrust_observed_shares", exact = TRUE)
      if (!is.null(observed)) obsShares <- observed / sum(observed, na.rm = TRUE)
      if (isTRUE(attr(object, "antitrust_missing_shares", exact = TRUE)))
        obsShares[] <- NA_real_
      calcShares(object, preMerger = TRUE, revenue = TRUE)
    } else calcShares(object, preMerger = TRUE)
    preShares <- drop(preShares/sum(preShares))
    preElast <- if (all(is.na(obsElast))) NA_real_ else elast(object, preMerger=TRUE, market=TRUE)

    res <- data.frame(
      Prices= 1 - obsPrices/prePrices,
      Shares=1 - obsShares/preShares,
      Margins= 1 - obsMargins/preMargins,
      'Market Elasticity'= 1 - obsElast/preElast,
      check.names = FALSE
    )*100

    #rmThese <- colSums(abs(res),na.rm=TRUE)

    #res[-1,'Market Elasticity'] <- NA



    rownames(res) <- labels


    return(res)
  }
)



#'@rdname Diagnostics-Methods
#'@export
setMethod(
  f= "calcDiagnostics",
  signature= "Cournot",
  definition=function(object){

    callNextMethod(object,label=object@labels[[1]])

  })
