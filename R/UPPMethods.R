#' @title Upward pricing pressure evaluated at baseline prices
#' @name UPP-Methods
#' @docType methods
#' @aliases upp upp-methods upp,ANY-method upp,Bertrand-method upp,AIDS-method upp,Auction2ndLogit-method
#'
#' @description Compute a screening measure for a proposed ownership or cost
#'   change at baseline prices.
#' @param object A merger result with an applicable model-specific method.
#' @return For Bertrand and AIDS, a vector indexed by products whose ownership
#'   rows changed. The second-score Logit method reports an auction-specific
#'   scalar. The measures have different scales across methods.
#'
#' @details The Bertrand method differences the ownership-weighted pricing
#'   first-order conditions before and after the change. It uses baseline
#'   shares and elasticities and evaluates both sets of costs at baseline
#'   prices. A positive value in the ordinary output-market formulation
#'   indicates incentive to raise price at that point. The result is a
#'   profit derivative with respect to a product's price, divided by the
#'   baseline quantity denominator used by its quantity shares. Both states
#'   use that same denominator. Each product's level margin is weighted by
#'   its seller's revenue retention and its quantity response to the price.
#'   On input markets a positive result favors raising the payment.
#'   AIDS requires all prices. Differentiated Cournot fits that inherit this
#'   method report the same price-perturbation screen. Their simulated
#'   equilibrium instead uses quantity first-order conditions. Interpret the
#'   derivative for a fixed product assortment. The second-score method uses win shares, diversion,
#'   conditional margins and any additive cost changes in its auction
#'   screen.
#' @seealso \code{\link{upp.bertrand}}, \code{\link{upp.cournot}},
#'   \code{\link{cmcr}}, \code{\link{calcPriceDelta}}
#' @include HHIMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "upp",
  def=function(object,...){standardGeneric("upp")}
)


##Method to compute upp
#'@rdname UPP-Methods
#'@export
setMethod(
  f= "upp",
  signature= "Bertrand",
  definition=function(object){

    ownerPre <- object@ownerPre
    ownerPost <- object@ownerPost
    isParty <- rowSums(abs(ownerPost - ownerPre)) > 0
    p <- object@pricePre
    shares <- calcShares(object, preMerger = TRUE, revenue = FALSE)
    # Scale quantities and their derivatives by the same baseline market size.
    if (methods::is(object, "LogitBLP")) {
      derivative <- elast(object, TRUE, partial = TRUE)
    } else if (any(p == 0, na.rm = TRUE) && methods::is(object, "Logit") && !methods::is(object, "CES")) {
      derivative <- numDeriv::jacobian(function(price) {
        changed <- object
        changed@pricePre <- price
        calcShares(changed, TRUE, revenue = FALSE)
      }, p)
    } else if (any(p == 0, na.rm = TRUE) && methods::is(object, "Linear") &&
               !methods::is(object, "LogLin") && !methods::is(object, "AIDS")) {
      derivative <- object@slopes / sum(calcQuantities(object, TRUE))
    } else {
      derivative <- sweep(elast(object, TRUE) * shares, 2L, p, "/")
    }

    gradient <- function(owner, cost, retention) {
      shares * diag(owner) * retention +
        drop((t(derivative) * owner) %*% (retention * (p - cost)))
    }
    direction <- if (object@output) 1 else -1
    result <- direction * (gradient(ownerPost, object@mcPost, getRetention(object, FALSE)) -
                           gradient(ownerPre, object@mcPre, getRetention(object, TRUE)))
    names(result) <- object@labels
    return(result[isParty])

  }
)

#'@rdname UPP-Methods
#'@export
setMethod(
  f= "upp",
  signature= "AIDS",
  definition=function(object){

    if(any(is.na(object@prices))){stop("UPP cannot be calculated without supplying values to 'prices'")}

    else{return(callNextMethod(object))}
  })


#'@rdname UPP-Methods
#'@export
setMethod(
  f= "upp",
  signature= "Auction2ndLogit",
  definition=function(object){

    shares <- calcShares(object,preMerger=TRUE,revenue=FALSE)
    diversion <- t(tcrossprod(shares,1/(1-shares)))
    diag(diversion) <- -1

    mcDelta <- object@mcDelta

    margins <- calcMargins(object,preMerger=TRUE)

    isParty <- abs(object@ownerPost - object@ownerPre)

    gross <- margins * shares * diversion * isParty
    gross <- sum(gross)

    isParty <- rowSums(isParty) > 0
    dpp <-  sum(mcDelta * diversion[,isParty], na.rm=TRUE)


    result <- gross + dpp


    return(result)

  }
)
