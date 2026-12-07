#' @title Methods for Calculating Diagnostics
#' @name Diagnostics-Methods
#' @docType methods
#'
#' @aliases calcDiagnostics calcDiagnostics,ANY-method calcDiagnostics,Bertrand-method calcDiagnostics,Cournot-method calcDiagnostics,AntitrustFit-method
#' @description Compare fitted and observed baseline moments. The Bertrand
#'   table reports 100 times (1 minus observed divided by fitted) for
#'   prices, within-inside shares, margins and market elasticity when
#'   available. These measures are separate from numerical equilibrium
#'   residuals and statistical uncertainty.
#' @param object An instance of one of the classes listed above.
#' @param labels A length-k vector of product labels. Default is object@labels.
#' @param ... Passed to the underlying model's \code{calcDiagnostics} method.
#'
#' @details \code{calcDiagnostics(fit)} dispatches through an
#'   \code{AntitrustFit} to its economic model. \code{summary(fit)}
#'   describes stored fit and calibration diagnostics, including
#'   route-specific checks. Some fitted classes specialize the output.
#' @seealso \code{\link{calibrate}}, \code{\link{summary-methods}},
#'   \code{\link{profileBLP}}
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
    preShares <- drop(calcShares(object, preMerger=TRUE))
    preShares <- drop(preShares/sum(preShares))
    preElast <- elast(object, preMerger=TRUE, market=TRUE)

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
