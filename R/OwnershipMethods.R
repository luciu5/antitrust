#' @title Methods for Manipulating Ownership Matrices
#' @name Ownership-methods
#' @docType methods
#' @aliases ownerToMatrix ownerToVec
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @examples showMethods(classes="Antitrust") # show all methods defined for the class
#'
#' @param object An instance of the Antitrust class.
#' @param preMerger The \sQuote{preMerger} takes
#' on a value of TRUE or FALSE, where TRUE invokes the method using the
#' pre-merger values, while FALSE invokes the method using the post-merger ownership structure.
#'
#' @description
#' \code{ownerToMatrix} converts an ownership vector (or factor) to a k x k matrix of
#' 1s and 0s.
#'
#' \code{ownerToVec} converts a k x k  ownership matrix to a length-k
#' vector whose values identify an owner.
#'
#' @return \code{ownerToMatrix()} returns a square matrix. Element
#'   \eqn{(i,j)} is the interest of the owner of product i in product j's
#'   profits (plants take the place of products in general Cournot).
#'   Owner labels give ones for common ownership and zeros elsewhere.
#'   \code{ownerToVec()} returns one numeric owner identifier per product
#'   or plant. For a matrix it selects an owner with an interest of at
#'   least one half, returning zero if none qualifies. For an ownership
#'   vector it calls \code{as.numeric()}. Character bidder IDs such as
#'   \code{"A"} then give \code{NA} with a warning. Use the original
#'   labels for reporting and the matrix for fractional interests.
#' @include CournotClasses.R
#' @keywords methods
NULL


setGeneric (
  name= "ownerToMatrix",
  def=function(object,...){standardGeneric("ownerToMatrix")}
)
setGeneric (
  name= "ownerToVec",
  def=function(object,...){standardGeneric("ownerToVec")}
)

.ownership_matches_ids <- function(owner, ids) {
    is.matrix(owner) && !is.null(ids) && !is.matrix(ids) &&
        all(dim(owner) == length(ids)) && isTRUE(all(owner == outer(ids, ids, "==")))
}

.model_owner_ids <- function(model, preMerger = TRUE) {
    owner <- if (preMerger) model@ownerPre else model@ownerPost
    if (!is.matrix(owner)) return(as.character(owner))
    attribute <- if (preMerger) "antitrust_owner_pre" else "antitrust_owner_post"
    ids <- attr(model, attribute, exact = TRUE)
    if (.ownership_matches_ids(owner, ids)) ids
}


## create ownership matrix
#'@rdname Ownership-methods
#'@export
setMethod(
  f= "ownerToMatrix",
  signature= "Antitrust",
  definition=function(object,preMerger=TRUE){


    ## transform ownerPre/ownerPost vector into matrix, when applicable

    if(preMerger) {thisOwner <- object@ownerPre}
    else{         thisOwner <- object@ownerPost}



    if(is.vector(thisOwner) || is.factor(thisOwner)){

      if(is.list(object@labels)){nprod <- length(object@labels[[1]])}
      else{nprod <- length(object@labels)}

      owners <- as.numeric(factor(thisOwner, levels= unique(thisOwner)))
      thisOwner <- matrix(0,ncol=nprod,nrow=nprod)


      for( o in unique(owners)){
        thisOwner [owners == o, owners == o] = 1
      }


    }


    return(thisOwner)

  }
)


## create ownership matrix

## convert ownership matrix to vector
#'@rdname Ownership-methods
#'@export
setMethod(
  f= "ownerToVec",
  signature= "Antitrust",
  definition=function(object,preMerger=TRUE){


    ## transform ownerPre/ownerPost matrix into an ownership vector

    if(preMerger) {thisOwner <- object@ownerPre}
    else{         thisOwner <- object@ownerPost}

    if(is.matrix(thisOwner)){

      thisOwner <- unique(thisOwner)
      mode(thisOwner) <- "numeric"
      thisOwner <- (thisOwner>=0.5) * (1: nrow(thisOwner))
      thisOwner <- apply(thisOwner,2,max)

    }


    return(as.numeric(thisOwner))
  }

)
