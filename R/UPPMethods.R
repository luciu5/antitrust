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
#'   share-weighted first-order-condition change, rather than a proportional
#'   price prediction or money per unit. AIDS uses this method when all
#'   prices are known. The second-score method uses win shares, diversion,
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

    isParty     <- rowSums( abs(object@ownerPost  - object@ownerPre) ) > 0
    
    output <- object@output

    ownerPre    <- object@ownerPre
    ownerPost   <- object@ownerPost


    elastPre       <- elast(object,preMerger=TRUE)
    pricesPre       <- object@pricePre
    sharesPre      <- calcShares(object,preMerger=TRUE)

    mcPre       <- object@mcPre
    mcPost      <- object@mcPost


    if(output){
     marginsPre      <-  1 - mcPre/pricesPre
      marginsPost      <- 1 - mcPost/pricesPre
    }
    else{
      marginsPre      <-  mcPre/pricesPre  - 1
      marginsPost      <- mcPost/pricesPre - 1
      
    }
    focPre  <-  sharesPre*diag(ownerPre) +(t(elastPre)*ownerPre)  %*% (sharesPre*marginsPre)
    focPost <-  sharesPre*diag(ownerPost)+(t(elastPre)*ownerPost) %*% (sharesPre*marginsPost)


    result <- as.vector(focPost-focPre) #Generalized Pricing Pressure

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
