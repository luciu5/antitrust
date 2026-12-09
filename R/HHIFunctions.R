#' @title Herfindahl-Hirschman Index
#' @name HHI-Functions
#' @aliases HHI
#' @description Calculate concentration in a market of k products. With
#' full ownership and control, the index is the sum of squared firm shares
#' on the 10,000-point scale. Include products sold by rivals as well as
#' by the merging parties.
#' @param shares A length-k vector of product shares on a consistent
#'   quantity or revenue basis. Supply shares normalized over the
#'   candidate market if that is the desired denominator.
#' @param owner A firm label for each product or a k by k ownership matrix.
#' The default assigns every product to a separate firm.
#' @param control A firm label for each product or a k by k control matrix.
#' By default, each positive ownership entry carries full control.
#' @details Supply shares as fractions of sales in the market being
#' measured. The function uses the supplied denominator. For example, two
#' independent sellers with shares of 0.6 and 0.4 have an HHI of 5,200.
#'
#' With fractional ownership, entry [i,j] is the fraction of product j's
#' profits earned by the owner of product i. The corresponding control
#' entry measures its authority over product j's pricing or output.
#' Separating the two permits a financial stake without a corresponding
#' transfer of control.
#' @return A scalar concentration index on the 10,000-point conventional
#'   HHI scale. A fully owned partition with shares summing to one has
#'   an index between zero and 10,000. Arbitrary combinations of
#'   fractional ownership and control can yield values above 10,000.
#' @references Salop, Steven and O'Brien, Daniel (2000)
#' \dQuote{Competitive Effects of Partial Ownership: Financial Interest and Corporate Control}
#' 67 Antitrust L.J. 559, pp. 559-614.
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @seealso \code{\link{HHI-Methods}} for computing HHI following merger simulation.
#'
#' @examples ## Consider five products: 1 and 2 belong to Firm A,
#' ## 3 and 4 to Firm B, and 5 to Firm C.
#' ## The pre-merger product market shares are
#'
#' shares = c(.15,.2,.25,.35,.05)
#' owner  = c("A","A","B","B","C")
#' nprod  = length(shares)
#'
#' HHI(shares,owner)
#'
#' ## Suppose that Firm A acquires a 75\% ownership stake in product 3, and
#' ## Firm B get a 10\% ownership stake in product 1. Assume that neither
#' ## firm cedes control of the product to the other.
#'
#' owner <- diag(nprod)
#'
#' owner[1,2] <- owner[2,1] <- owner[3,4] <- owner[4,3] <- 1
#' control <- owner
#' owner[1,1] <- owner[2,1] <- .9
#' owner[3,1] <- owner[4,1] <- .1
#' owner[1,3] <- owner[2,3] <- .75
#' owner[3,3] <- owner[4,3] <- .25
#'
#' HHI(shares,owner,control)
#'
#' ## Suppose now that in addition to the ownership stakes described
#' ## earlier, B receives 30\% of the control of product 1
#' control[1,1] <- control[2,1] <- .7
#' control[3,1] <- control[4,1] <- .3
#'
#' HHI(shares,owner,control)
#'
#' @include CournotFunctions.R
NULL

#'@rdname HHI-Functions
#'@export
HHI <- function(shares,
                owner=diag(length(shares)),
                control){

  nprod <- length(shares)

  if(!(is.vector(shares))){
    stop("'shares' must be a vector")}

  if(any(shares < 0,na.rm=TRUE) ||
     any(shares >1,na.rm=TRUE) ) {
    stop("'shares'  must be between 0 and 1")}


  ## transform pre-merger ownership vector into matrix##
  if(is.vector(owner) ||
     is.factor(owner)){

    if(nprod != length(owner)){
      stop("'shares' and 'owner' vectors must be the same length")}

    owners <- as.numeric(factor(owner))
    owner <- matrix(0,ncol=nprod,nrow=nprod)

    for( o in unique(owners)){
      owner[owners == o, owners == o] = 1
    }

    rm(owners)

  }

  else if(!is.matrix(owner) ||
          ncol(owner) != nrow(owner) ||
          ncol(owner) != nprod ||
          any(owner < 0 | owner > 1,na.rm=TRUE)){

    stop("'owner' must be a square matrix whose dimensions equal the length of 'shares' and whose elements are between 0 and 1")
  }


  if(missing(control)){
    control <- owner>0
  }

  else if(is.vector(control) ||
          is.factor(control)){

    if(nprod != length(control)){
      stop("'shares' and 'control' vectors must be the same length")}

    controls <- as.numeric(factor(control))
    control <- matrix(0,ncol=nprod,nrow=nprod)

    for( c in unique(controls)){
      control[controls == c, controls == c] = 1
    }

    rm(controls)
  }

  else if (!is.matrix(control) ||
           ncol(control) != nrow(control) ||
           ncol(control) != nprod ||
           any(control < 0 | control > 1,na.rm=TRUE)
  ){
    stop("'control' must be a square matrix whose dimensions equal the length of 'shares' and whose elements are between 0 and 1")

  }

  weights <- crossprod(control,owner)
  weights <- t(t(weights)/diag(weights)) # divide each element by its corresponding diagonal

  shares <- shares*100
  result <- as.vector(shares %*% weights %*% shares)



  return(result)




}

