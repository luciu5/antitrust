#' @title Methods For Calculating Upwards Pricing Pressure Index (Bertrand)
#' @name UPP-Methods
#' @docType methods
#'
#' @aliases upp-methods
#' upp,ANY-method
#' upp,Bertrand-method
#' upp,AIDS-method
#' upp,Auction2ndLogit-method
#'
#' @description Calculate the Upwards Pricing Pressure Index
#' for the products of merging firms playing a differentiated
#' products Bertrand pricing game.
#'
#' @param object An instance of one of the classes listed above.
#'
#' @details \code{upp} uses the results from the merger simulation and
#' calibration to compute the upwards pricing pressure of the merger on
#' each merging parties' products.
#' @return For Bertrand models, the change in the portfolio profit gradient
#' for each merging product at baseline prices, per potential buyer.
#' The sign is reversed in input markets.
#'
#' @seealso \code{\link{upp.bertrand}} calculates net UPP
#' without the need to first calibrate a demand system and simulate a merger.
#'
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

    gradient <- function(owner, cost) {
      shares * diag(owner) +
        drop((t(derivative) * owner) %*% (p - cost))
    }
    direction <- if (object@output) 1 else -1
    result <- direction * (gradient(ownerPost, object@mcPost) -
                           gradient(ownerPre, object@mcPre))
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
