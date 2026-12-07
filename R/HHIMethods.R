#' @title Herfindahl-Hirschman index from simulated shares
#' @name HHI-Methods
#' @docType methods
#' @aliases hhi hhi,ANY-method hhi,Bertrand-method hhi,Cournot-method
#'
#' @description Calculate concentration on the conventional HHI scale
#'   using a fitted model's predicted shares.
#' @param object A fitted or simulated \code{Bertrand} or general
#'   \code{Cournot} model.
#' @param preMerger TRUE (default) uses baseline shares. FALSE uses
#'   counterfactual shares.
#' @param revenue TRUE for revenue shares, FALSE (default) for quantity shares.
#' @param insideonly For Bertrand, TRUE (default) renormalizes the inside shares
#'   to sum to one. FALSE uses the original modeled-product share denominator;
#'   it does not add a firm representing the outside option.
#' @return A scalar for Bertrand and a vector by product for general Cournot.
#' @details With conventional ownership, the Bertrand index sums the squares
#'   of firm shares stated in percent. Fractional ownership instead uses
#'   weights derived from both ownership and control and can exceed the
#'   conventional 10,000-point maximum. The current general
#'   Cournot method uses baseline ownership in both states, so a
#'   counterfactual call does not measure the full effect of changed
#'   ownership on concentration. Use \code{\link{HHI}} with explicit
#'   counterfactual ownership when that distinction matters.
#' @seealso \code{\link{HHI}}, \code{\link{calcShares}},
#'   \code{\link{HypoMonTest}}
#' @include HypoMonMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "hhi",
  def=function(object,...){standardGeneric("hhi")}
)


## Method to compute HHI
#'@rdname HHI-Methods
#'@export
setMethod(
  f= "hhi",
  signature= "Bertrand",
  definition=function(object,preMerger=TRUE,revenue=FALSE, insideonly=TRUE){

    if(preMerger){owner <- object@ownerPre}
    else{owner <- object@ownerPost}

    control <- owner>0              #assumes that a firm can set prices
    #on products over which it has partial ownership

    weights <- crossprod(control,owner)
    weights <- t(t(weights)/diag(weights)) # divide each element by its corresponding diagonal

    shares <- calcShares(object,preMerger,revenue)

    if(insideonly) shares <- shares/sum(shares, na.rm=TRUE) # hhi is typically defined over inside goods

    shares <- shares *100

    shares[is.na(shares)] <- 0

    result <- as.vector(shares %*% weights %*% shares)




    return(result)



  }
)


## Method to compute HHI
#'@rdname HHI-Methods
#'@export
setMethod(
  f= "hhi",
  signature= "Cournot",
  definition=function(object,preMerger=TRUE, revenue = FALSE){

    shares <- calcShares(object,preMerger=preMerger,revenue=revenue)
    shares[is.na(shares)] <- 0
    if(preMerger) {owner <- object@ownerPre}
    else{owner <- object@ownerPre}

    hhi <- colSums((owner %*% (shares*100))^2, na.rm =TRUE)

    return(hhi)

  })




## Method to compute HHI
