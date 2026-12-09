#' @title Compensating Marginal Cost Reductions and Upwards Pricing Pressure (Cournot)
#' @name CMCRCournot-Functions
#' @aliases cmcr.cournot cmcr.cournot2 upp.cournot
#' @description Screen a merger between two suppliers of a homogeneous
#' product. CMCR measures the cost savings needed to offset the merger's
#' incentive to restrict output. UPP measures the pricing pressure that
#' remains after any specified cost changes.
#' @param shares A length-2 vector containing merging party quantity shares.
#' @param mktElast Absolute value of the industry price elasticity of demand,
#' a positive scalar.
#' @param prices The common price of the homogeneous product, a single number.
#' @param margins The merging parties' proportional pre-merger margins.
#' @param party If TRUE calculate a length-2 vector of individual party CMCRs.
#' If FALSE calculate share-weighted CMCR relative to share-weighted pre-merger
#' marginal costs. Default is FALSE
#' @param ownerPre EITHER a vector of length 2 whose values
#' indicate which of the merging parties produced a product pre-merger OR
#' a 2 x 2 matrix of pre-merger ownership shares.
#' @param ownerPost A 2 x 2 matrix of post-merger
#' ownership shares. Default is a 2 x 2 matrix of 1s.
#' @param mcDelta A vector of length 2 where each element equals the
#' proportional change in a product's marginal costs due to
#' the merger. Default is 0, which assumes that the merger does not
#' affect any products' marginal cost.
#' @param rel A length 1 character vector indicating whether CMCR should be calculated
#' relative to pre-merger cost (\code{"cost"}) or pre-merger price (\code{"price"}),
#' Default is \code{"cost"}.
#' @param labels A length-2 vector of product labels.
#'
#' @details For two independently owned firms choosing quantities in the
#' same market, the Cournot first-order condition gives each firm's
#' proportional margin as its quantity share divided by the absolute
#' industry elasticity. Thus \code{cmcr.cournot()} can use shares and
#' elasticity, while \code{cmcr.cournot2()} can use observed margins to
#' answer the same question. The parties' shares are fractions of total
#' market output, including output from rivals.
#'
#' @return The CMCR functions return required reductions in percent of
#' pre-merger marginal cost (\code{rel = "cost"}) or price
#' (\code{rel = "price"}). The default combines the two plants using their
#' output shares. With \code{party = TRUE}, the result gives the reduction
#' for each party. \code{upp.cournot()} returns net pricing pressure for
#' each party in percent of the common price.
#' @references  Froeb, Luke and Werden, Gregory (1998).
#' \dQuote{A robust test for consumer welfare enhancing mergers among sellers
#' of a homogeneous product.}
#' \emph{Economics Letters}, \bold{58}(3), pp. 367 - 369.
#' 
#' Werden, Gregory and Froeb, Luke (2008). \dQuote{Unilateral Competitive Effects of Horizontal Mergers}, 
#' in Paolo Buccirossi (ed), Handbook of Antitrust Economics (MIT Press).
#' @author Charles Taragin
#' @seealso \code{\link{cmcr.bertrand}} for a differentiated products Bertrand version of this measure.
#'
#' @examples
#' ## Standalone Cournot screening with two merging firms.
#' shares <- c(.05, .65)
#' industry_elasticity <- 1.9
#' cmcr.cournot(shares, industry_elasticity, rel = "cost")
#' cmcr.cournot2(shares / industry_elasticity, party = TRUE,
#'   rel = "cost")
#'
#' @include CMCRBertrandFunctions.R
NULL

#'@rdname CMCRCournot-Functions
#'@export
cmcr.cournot <- function(shares,mktElast,
                         party=FALSE,
                         rel=c("cost","price"),
                         labels=names(shares)){

  rel=match.arg(rel)
  
  if(!is.vector(shares) || length(shares)!=2) { stop("'shares'  must be a vector of length 2")}
  if(!is.vector(mktElast) || length(mktElast)!=1) { stop("'mktElast'  must be a vector of length 1")}
  if(any(shares < 0,na.rm=TRUE) ||
     any(shares >1,na.rm=TRUE) ) {
    stop("'shares'  must be between 0 and 1")}
  if(any(mktElast < 0,na.rm=TRUE)) { stop("'mktElast'  must be positive")}
  
  if(party){
  denom <- if (rel == "cost") mktElast - shares else mktElast
  mcDelta <- rev(shares) / denom
  names(mcDelta) <- labels
  }
  
  else{
  denom <- mktElast*sum(shares)
  
  if(rel == "cost"){ denom <- denom - sum(shares^2)}
  
  mcDelta <- 2*prod(shares)/denom
}

  return(mcDelta*100)
}


#'@rdname CMCRCournot-Functions
#'@export
cmcr.cournot2 <- function(margins,
                          rel=c("cost","price"),
                          party=FALSE,
                          labels=names(margins)){
  
  rel=match.arg(rel)
  
  if(is.null(labels)){labels <- paste("Prod",1:length(margins),sep="")}
  if(!is.character(labels) || length(labels)!=length(margins)){
    stop("labels must be a  length 2 character vector")}
  
  if(!is.numeric(margins) || length(margins)!=2) { stop("'margins'  must be a vector of length 2")}
  if(any(margins < 0,na.rm=TRUE) ||
     any(margins >1,na.rm=TRUE) ) {
    stop("'margins'  must be between 0 and 1")}
  
  if(party){
  mcDelta <- rev(margins)
  
  if(rel =="cost"){ mcDelta <-  mcDelta/( 1- margins)}
  names(mcDelta) <- labels
  
  }
  else{
    mcDelta <- 2*prod(margins)
    
    denom <- sum(margins)
    
    if(rel =="cost"){ denom <-  denom - sum(margins^2)}
    
    mcDelta <- mcDelta/denom
  }
  
  
  
  return(mcDelta*100)
}

#'@rdname CMCRCournot-Functions
#'@export
upp.cournot <- function(prices, margins, ownerPre,
                        ownerPost=matrix(1,ncol=length(prices), nrow=length(prices)),
                        mcDelta=rep(0,length(prices)),
                        labels=names(margins))
{

  if(is.null(labels)){labels <- paste("Prod",1:length(prices),sep="")}
  
  if(!is.vector(prices) || length(prices) !=1){ stop("'prices'  must be a vector of length 1")}
  
  prices <- rep(prices,2)
  
  diversions <- matrix(1,ncol=2,nrow=2); diag(diversions) <- -1

  result <- upp.bertrand(prices, margins, diversions, ownerPre,
                         ownerPost = ownerPost, mcDelta = mcDelta,
                         labels = labels)

  return(result)

}
