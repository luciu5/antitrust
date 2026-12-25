#' @title Quantity and revenue diversion
#' @name Diversion-Methods
#' @docType methods
#' @aliases diversion-methods diversion diversion,ANY-method diversion,AIDS-method diversion,Bertrand-method
#'
#' @description Measure how sales are redistributed when one product changes its price.
#' @param object A fitted \code{\linkS4class{Bertrand}} or \code{\linkS4class{AIDS}}
#'   model or a subclass with the required share and elasticity methods.
#' @param pre Use the state immediately before the selected step (TRUE, the default)
#'   or its outcome (FALSE).
#' @param revenue If FALSE, report quantity diversion. If TRUE, use the
#'   class-specific revenue convention below. Defaults to FALSE for
#'   \code{Bertrand} and TRUE for \code{AIDS} and its subclasses.
#' @return A labeled product-by-product matrix. Row \eqn{i} is the product
#'   whose price changes; column \eqn{j} is the destination. The diagonal is
#'   \eqn{-1} when the ratio is defined. Missing shares, prices or zero own
#'   derivatives may yield nonfinite entries.
#'
#' @details If \eqn{q} denotes quantities, quantity diversion from \eqn{i} to
#'   \eqn{j} is \eqn{-(dq_j/dp_i)/(dq_i/dp_i)}. Equivalently, use
#'   \eqn{-E_{ji}s_j/(E_{ii}s_i)}, where \eqn{E_{ji}} is the elasticity of
#'   demand for \eqn{j} with respect to price \eqn{i}, and the \eqn{s} are
#'   quantity shares. Modeled destinations need not capture all lost sales.
#'   \code{\link{elast}} uses the transpose orientation for its response and
#'   price indices.
#'
#'   With \code{revenue = TRUE}, the general Bertrand method multiplies
#'   quantity diversion by \eqn{p_j/p_i}. It values the units lost and gained
#'   at the prices prevailing in the selected state. An actual derivative
#'   of own revenue also includes the product's price change on units still sold.
#'
#'   For AIDS and PCAIDS, \code{revenue = TRUE} uses the calibrated budget-share
#'   slopes \eqn{-B_{ji}/B_{ii}} in both states. For \code{revenue = FALSE}
#'   it uses the general quantity method. Quantity diversion requires
#'   observed prices and may be unavailable in a shares-only AIDS fit.
#' @seealso \code{\link{elast}}, \code{\link{diversionHypoMon}},
#'   \code{\link{cmcr.bertrand}}
#' @examples
#' fit <- calibrate("logit", "bertrand",
#'   prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
#'   margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
#'   insideSize = 100)
#' # Of every 100 units A loses after a small price increase, how many go to B?
#' 100 * diversion(fit, revenue = FALSE)[1, 2]
#' @details Pass an \code{\linkS4class{AntitrustFit}} to evaluate the
#'   baseline with the underlying model's usual options. For post-merger
#'   outcomes, use the model returned by \code{\link{simulate}}.
#' @include UPPMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "diversion",
  def = function(object, ...) {
    .check_state_selector(...names())
    standardGeneric("diversion")
  }
)

## Method to compute diversion
#'@rdname Diversion-Methods
#'@export
setMethod(
  f= "diversion",
  signature= "Bertrand",
  definition=function(object,pre=TRUE,revenue=FALSE){



    labels  <- object@labels
    output  <-  calcShares(object,pre,revenue)


    elasticity <- elast(object,pre)



    if(revenue){
      diversion <- t(elasticity) / (diag(elasticity)-1)
      diversion <- -1 * diversion / diag(diversion)
    }

    else{
      diversion <- -1 * t(elasticity) / diag(elasticity)
    }

    diversion <- diversion * tcrossprod(1/output,output)
    dimnames(diversion) <-  list(labels,labels)

    return(diversion)
  }
)


#'@rdname Diversion-Methods
#'@export
setMethod(
  f= "diversion",
  signature= "AIDS",
  definition=function(object,pre=TRUE,revenue=TRUE){

    if(revenue){
      diversion <- -t(object@slopes)/diag(object@slopes)
      dimnames(diversion) <-  list(object@labels,object@labels)
      return(diversion)
    }

    else{callNextMethod(object,pre,revenue)}

  }

)
