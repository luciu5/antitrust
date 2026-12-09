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
#' @details Suppose two firms selling substitutes come under common ownership.
#'   A price increase on one product can now divert sales to another product
#'   on which the same owner earns a margin. To measure this incentive, the
#'   Bertrand method compares the derivatives of portfolio profit before and
#'   after the merger at the original prices. Each gained or lost unit is
#'   valued at its product's retained level margin using the costs in the
#'   relevant state. The two derivatives use the same baseline quantity
#'   denominator as the quantity shares. Positive pressure favors a higher
#'   output price, or a higher payment in an input market.
#'
#'   The calculation holds the assortment fixed. AIDS requires observed
#'   prices for every product. Differentiated Cournot fits inherit this
#'   price-perturbation screen, although their simulated equilibria solve
#'   quantity-setting conditions. The second-score Logit method uses win
#'   shares, diversion, conditional margins and additive cost changes to
#'   screen the auction.
#' @seealso \code{\link{upp.bertrand}}, \code{\link{upp.cournot}},
#'   \code{\link{cmcr}}, \code{\link{calcPriceDelta}}
#' @examples
#' fit <- calibrate("logit", "bertrand",
#'   prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
#'   margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
#'   insideSize = 100)
#' merged <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' # Positive pressure at the original prices favors a price increase.
#' upp(merged)
#' @details This comparison requires a solved proposal. With a fitted
#'   market, first call \code{\link{simulate}} on the fit and the counterfactual.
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
