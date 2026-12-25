#' @title Herfindahl-Hirschman index from simulated shares
#' @name HHI-Methods
#' @docType methods
#' @aliases hhi hhi,ANY-method hhi,Bertrand-method hhi,Cournot-method
#'
#' @description Calculate concentration on the conventional HHI scale
#'   using a fitted model's predicted shares.
#' @param object A fitted or simulated \code{Bertrand} or general
#'   \code{Cournot} model.
#' @param pre Use the state immediately before the selected step (TRUE, the default)
#'   or its outcome (FALSE).
#' @param revenue TRUE for revenue shares, FALSE (default) for quantity shares.
#' @param insideonly For Bertrand, TRUE (default) renormalizes the inside shares
#'   to sum to one. FALSE uses the original modeled-product share denominator;
#'   it does not add a firm representing the outside option.
#' @return A scalar for Bertrand and a vector by product for general Cournot.
#' @details With conventional ownership, the Bertrand index sums the squares
#'   of firm shares stated in percent. Fractional ownership instead uses
#'   weights derived from both ownership and control and can exceed the
#'   conventional 10,000-point maximum. For general Cournot the index
#'   uses plant shares and ownership from the selected state, separately
#'   for each product market. Under full ownership each firm's plants
#'   are aggregated before squaring its share.
#' @seealso \code{\link{HHI}}, \code{\link{calcShares}},
#'   \code{\link{HypoMonTest}}
#' @include HypoMonMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "hhi",
  def = function(object, ...) {
    .check_state_selector(...names())
    standardGeneric("hhi")
  }
)


## Method to compute HHI
#'@rdname HHI-Methods
#'@export
setMethod(
  f= "hhi",
  signature= "Bertrand",
  definition=function(object,pre=TRUE,revenue=FALSE, insideonly=TRUE){

    if(pre){owner <- object@ownerPre}
    else{owner <- object@ownerPost}

    control <- owner>0              #assumes that a firm can set prices
    #on products over which it has partial ownership

    weights <- crossprod(control,owner)
    weights <- t(t(weights)/diag(weights)) # divide each element by its corresponding diagonal

    shares <- calcShares(object,pre,revenue)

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
  definition=function(object,pre=TRUE, revenue = FALSE){

    shares <- calcShares(object,pre=pre,revenue=revenue)
    shares[is.na(shares)] <- 0
    owner <- if (pre) object@ownerPre else object@ownerPost
    apply(shares, 2L, HHI, owner = owner)
  })




## Method to compute HHI
