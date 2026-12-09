#' @title Producer Surplus Methods
#' @name PS-methods
#' @docType methods
#' @aliases calcProducerSurplus calcProducerSurplus,ANY-method calcProducerSurplus,Bertrand-method calcProducerSurplus,Cournot-method
#'
#' @description In the following methods, \code{calcProducerSurplus} computes the expected profits of each supplier
#' with the game depending on the class. The available classes are: Bertrand, Cournot, and Auction2ndCap.
#'
#' @param object An instance of one of the classes listed above.
#' @param preMerger If TRUE, returns pre-merger outcome. If FALSE, returns post-merger outcome. Default is TRUE.
#' @param exAnte If \sQuote{exAnte} equals TRUE then the
#' \emph{ex ante} expected result for each firm is produced, while FALSE produces the
#' expected result conditional on each firm winning the auction. Default is TRUE.
#' @return For price-setting models, a vector by product; for general
#'   Cournot, surplus by plant; for the capacity auction, expected
#'   surplus by supplier on the selected conditioning basis.
#' @details Producer surplus is sales revenue net of variable cost.
#'   Price-setting methods use level margins multiplied by quantity and
#'   seller revenue retention when applicable. With no known quantity
#'   scale, the Bertrand method warns and uses normalized quantity
#'   shares. It then reports a share-scaled measure. General Cournot
#'   subtracts modeled plant variable cost from plant revenues.
#' @seealso \code{\link{CV}}, \code{\link{calcVC}}, \code{\link{calcRevenues}}
#' @details Pass an \code{\linkS4class{AntitrustFit}} to evaluate the
#'   baseline with the underlying model's usual options. For post-merger
#'   outcomes, use the model returned by \code{\link{simulate}}.
#' @include PriceDeltaMethods.R
#' @keywords methods
NULL


setGeneric (
  name= "calcProducerSurplus",
  def=function(object,...){standardGeneric("calcProducerSurplus")}
)


## compute producer surplus
#'@rdname PS-methods
#'@export
setMethod(
  f= "calcProducerSurplus",
  signature= "Bertrand",
  definition=function(object,preMerger=TRUE){


    margins <- calcMargins(object,preMerger,level=TRUE)


    output <- calcQuantities(object,preMerger)

    if (all(is.na(output))){
      warning("'insideSize' is missing; using normalized shares instead of quantities. Producer-surplus results are not in market units.")
      output <- calcShares(object,preMerger,revenue=FALSE)
    }

    ps <- getRetention(object, preMerger) * margins * output
    names(ps) <- object@labels

    return(ps)
  }

)



#'@rdname PS-methods
#'@export
setMethod(
  f= "calcProducerSurplus",
  signature= "Auction2ndCap",
  definition=function(object,preMerger=TRUE,exAnte=TRUE){

    sellerCostBounds <-object@sellerCostBounds
    if(preMerger){r    <- object@reservePre}
    else{r    <- object@reservePost}


    capacities <- .auction_capacities(object, preMerger)
    totCap <- sum(capacities, na.rm = TRUE)
    espIntegrand = function(c,t){
      sellerCostParms <- c(list(c),as.list(object@sellerCostParms),
                           lower.tail=as.list(object@sellerCostCDFLowerTail))
      Fc <- do.call(match.fun(object@sellerCostCDF),sellerCostParms)
      val <- (1-Fc)^(totCap-t)-(1-Fc)^totCap
    }


    retval <- sapply(
      capacities,
      function(t.i) {
        if (is.na(t.i)) return(NA_real_)

        if( r < sellerCostBounds[2]) {
          retval <- integrate(espIntegrand,lower=sellerCostBounds[1],upper=r,
                              stop.on.error = FALSE,t=t.i)$value
        }
        else {
          retval <- integrate(espIntegrand,lower=sellerCostBounds[1],upper=sellerCostBounds[2],
                              stop.on.error = FALSE,t=t.i)$value
        }

        return(retval)
      })

    if (!exAnte) {
      win <- calcShares(object, preMerger = preMerger, exAnte = TRUE)
      retval <- ifelse(win > 0, retval / win, NA_real_)
    }
    return(retval)
  })


## compute producer surplus
#'@rdname PS-methods
#'@export
setMethod(
  f= "calcProducerSurplus",
  signature= "Cournot",
  definition=function(object,preMerger=TRUE){


    rev <-  calcRevenues(object, preMerger= preMerger)
    vc <- calcVC(object, preMerger= preMerger)

    if (is.matrix(rev) && ncol(rev) == length(getRetention(object, preMerger))) {
      rev <- sweep(rev, 2L, getRetention(object, preMerger), "*")
    }
    ps <- rowSums(rev, na.rm=TRUE) - vc
    names(ps) <- object@labels[[1]]

    return(ps)
  }

)
