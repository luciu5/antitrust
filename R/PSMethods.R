#' @title Producer Surplus Methods
#' @name PS-methods
#' @docType methods
#' @aliases calcProducerSurplus calcProducerSurplus,ANY-method calcProducerSurplus,Bertrand-method calcProducerSurplus,Cournot-method
#'
#' @description In the following methods, \code{calcProducerSurplus} computes the expected profits of each supplier
#' with the game depending on the class. The available classes are: Bertrand, Cournot, and Auction2ndCap.
#'
#' @param object An instance of one of the classes listed above.
#' @param pre Use the state immediately before the selected step (TRUE, the default)
#'   or its outcome (FALSE).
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
  def = function(object, ...) {
    .check_state_selector(...names())
    standardGeneric("calcProducerSurplus")
  }
)


## compute producer surplus
#'@rdname PS-methods
#'@export
setMethod(
  f= "calcProducerSurplus",
  signature= "Bertrand",
  definition=function(object,pre=TRUE){


    margins <- calcMargins(object,pre,level=TRUE)


    output <- calcQuantities(object,pre)

    if (all(is.na(output))){
      warning("'insideSize' is missing; using normalized shares instead of quantities. Producer-surplus results are not in market units.")
      output <- calcShares(object,pre,revenue=FALSE)
    }

    ps <- getRetention(object, pre) * margins * output
    names(ps) <- object@labels

    return(ps)
  }

)



#'@rdname PS-methods
#'@export
setMethod(
  f= "calcProducerSurplus",
  signature= "Auction2ndCap",
  definition=function(object,pre=TRUE,exAnte=TRUE){

    sellerCostBounds <-object@sellerCostBounds
    if(pre){r    <- object@reservePre}
    else{r    <- object@reservePost}


    capacities <- .auction_capacities(object, pre)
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
      win <- calcShares(object, pre = pre, exAnte = TRUE)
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
  definition=function(object,pre=TRUE){


    rev <-  calcRevenues(object, pre= pre)
    vc <- calcVC(object, pre= pre)

    if (is.matrix(rev) && ncol(rev) == length(getRetention(object, pre))) {
      rev <- sweep(rev, 2L, getRetention(object, pre), "*")
    }
    ps <- rowSums(rev, na.rm=TRUE) - vc
    names(ps) <- object@labels[[1]]

    return(ps)
  }

)
