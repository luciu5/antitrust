#' @title (Nested) AIDS Calibration and Merger Simulation
#' @name AIDS-Functions
#' @aliases aids pcaids pcaids.nests
#' @description Calibrates consumer demand using (nested) AIDS and then
#' simulates the price effect of a merger between two firms
#' under the assumption that all firms in the market are playing
#' a differentiated products Bertrand game.
#' @description Below let k denote the number of products produced by all firms.
#'
#' @param shares A length k vector of product revenue shares. All shares must
#' be between 0 and 1.
#' @param margins Length-k proportional product margins. Use \code{NA}
#'   for unavailable moments where permitted. Plain PCAIDS uses
#'   elasticity anchors; nested PCAIDS also uses margins.
#' @param prices A length-k vector of product prices. Default is missing, in
#' which case demand intercepts are not calibrated.
#' @param knownElast A negative number equal to the pre-merger own-price
#' elasticity for any of the k products.
#' @param mktElast A negative number equal to the industry pre-merger
#' price elasticity. Default is NA for  \code{aids} and -1 for \code{pcaids}.
#' @param diversions A k x k matrix of diversion ratios with diagonal
#' elements equal to -1. Default is missing, in which case diversion
#' according to revenue share is assumed.
#' @param ownerPre EITHER a vector of length k whose values
#' indicate which firm produced a product before the merger OR a
#' k x k matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length k whose values
#' indicate which firm produced a product after the merger OR
#' a k x k matrix of post-merger ownership shares.
#' @param knownElastIndex An integer equal to the position of the
#' \sQuote{knownElast} product in the \sQuote{shares} vector. Default is 1, which
#' assumes that the own-price elasticity of the first product is
#' known.
#' @param insideSize  Total expenditure (revenues) on products included in the simulation.
#' @param nests A length k vector identifying which nest a product
#' belongs to. Default is that all products belong to a single nest.
#' @param mcDelta A vector of length k where each element equals the
#' proportional change in a product's marginal costs due to
#' the merger. Default is 0, which assumes that the merger does not
#' affect any products' marginal cost.
#' @param subset A vector of length k where each element equals TRUE if
#' the product indexed by that element should be included in the
#' post-merger simulation and FALSE if it should be excluded. Default is a
#' length k vector of TRUE.
#' @param parmStart \code{aids} only. A vector of length 2 whose elements give an
#' initial guess for "known" element of the diagonal of the demand matrix
#' and the market elasticity.
#' @param priceStart A vector of length k whose elements give an
#' initial guess of the proportional change in price caused by the
#' merger. The default is to draw k random elements from a [0,1] uniform
#' distribution.
#' @param isMax If TRUE, checks to see whether computed price equilibrium
#' locally maximizes firm profits and returns a warning if not. Default is FALSE.
#' @param nestsParmStart A vector of starting values used to solve for
#' price coefficient and nest parameters. If missing then the random
#' draws with the appropriate restrictions are employed.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters passed to
#' the calibration routine optimizer (typically the \code{calcSlopes} method).
#' @param control.equ A list of  \code{\link[BB]{BBsolve}} control parameters passed to
#' the non-linear equation solver (typically the \code{calcPrices} method).
#' @param labels A k-length vector of labels.
#' @param ... Additional options to feed to the \code{\link[BB]{BBsolve}}
#' optimizer used to solve for equilibrium prices.
#'
#' @details The linear approximate Almost Ideal Demand System used here
#'   describes how spending shifts among products as prices change.
#'   \code{aids} uses revenue shares, observed margins and restrictions on
#'   diversion to calibrate demand slopes without product-specific income
#'   effects. Those slopes enter the Bertrand equations that determine
#'   proportional price changes after the merger.
#' Observed prices also allow the constructor to recover the demand
#' intercepts. Supply prices to obtain pre- and post-merger price levels
#' or to calculate compensating variation.
#' \code{aids} assumes that diversion between the products
#' in the market occurs according to revenue share. This assumption may be relaxed
#' by setting \sQuote{diversions} equal to a k x k matrix of diversion
#' ratios. The diagonal of this matrix must equal -1, the off-diagonal
#' elements must be between 0 and 1, and each row, including the
#' diagonal, must sum to zero. These ratios refer to budget-share
#' slopes, with the price-changing product in each row and the
#' recipient in each column.
#'
#' \code{pcaids} is almost identical to \code{aids}, but instead of
#' assuming that at least two margins are known, \code{pcaids} assumes
#' that the own-price elasticity of any single
#' product, and the industry-wide own-price elasticity, are
#' known. \code{pcaids} and \code{pcaids.nests} use shares and
#' predict proportional price changes without observed price levels.
#'
#' \code{pcaids.nests} extends \code{pcaids} by allowing products
#' to be grouped into nests. Although products within the same nest still
#' have the independence of irrelevant alternatives (IIA) property,
#' products in different nests do not. Note that the \sQuote{diversions}
#' argument is absent from \code{pcaids.nests}.
#'
#' \code{pcaids.nests}  assumes that the share diversion between nests is symmetric
#' (i.e for 2 nests A and B, the diversion from A to B is the same as B to
#' A). Therefore, if there are \eqn{w} nests, \eqn{2\le w \le k}{2 <= w <=k}, then the model
#' must estimate \eqn{w(w-1)/2} distinct nesting parameters. To accomplish
#' this, \code{pcaids.nests} uses margin information to produce estimates of
#' the nesting parameters. It is important to note that the number of
#' supplied margins must be at least as great as the number of nesting
#' parameters in order for PCAIDS to work.
#'
#' The nesting parameters are constrained to be between 0 and
#' 1. Therefore, one way to test the validity of the nesting structure is
#' to check whether the nesting parameters are between 0 and 1. The value
#' of the nesting parameters may be obtained from calling either the \sQuote{summary} or
#' \sQuote{getNestsParms} functions.
#'
#' @section Calibration equations:
#' Let \eqn{w_i} be product i's budget share and \eqn{B_{ij}} its
#' share slope with respect to the log price of j. With industry price
#' elasticity \eqn{\eta}, the quantity elasticity matrix used in
#' Bertrand pricing is
#' \deqn{E_{ij}=\frac{B_{ij}}{w_i}+(1+\eta)w_j-\mathbf{1}_{i=j}.}
#' At observed prices, the share intercept vector is
#' \eqn{w-B\log p}. Predicted proportional margins \eqn{\hat m_j} solve
#' \eqn{\Omega_{ii}w_i+\sum_j\Omega_{ij}E_{ji}w_j\hat m_j=0},
#' where \eqn{\Omega_{ij}} weights j's profit in i's pricing decision.
#'
#' In \code{aids()}, write \eqn{D_{ij}} for budget-share diversion from i
#' to j and \eqn{b_i=B_{ii}}. For the reference product k with nonzero
#' diversion links, the candidate slopes are
#' \deqn{b_i=b_k D_{ki}/D_{ik},\qquad B_{ji}=-b_iD_{ij}.}
#' The fit chooses \eqn{b_k} and \eqn{\eta} using relative margin
#' residuals, pairwise symmetry residuals and the supplied
#' \code{mktElast} moment, when available.
#'
#' Adding up requires zero column sums of \eqn{B}, homogeneity requires
#' zero row sums, and Slutsky symmetry requires \eqn{B=B^\top}.
#' For the conditional budget-share system, the expenditure-normalized
#' compensated substitution matrix is
#' \deqn{K_{ij}=B_{ij}+w_iw_j-\mathbf{1}_{i=j}w_i.}
#' Its symmetry follows from that of \eqn{B}. Demand curvature requires
#' \eqn{K} to be negative semidefinite at the shares being evaluated.
#' The calibration penalizes departures from symmetry for custom
#' diversion and does not impose the full curvature restriction.
#'
#' @return \code{aids} returns an instance of class
#' \code{\linkS4class{AIDS}}, a child class of \code{\linkS4class{Linear}}.
#' \code{pcaids} returns an instance of class
#' \code{\linkS4class{PCAIDS}}, while \code{pcaids.nests} returns an
#' instance of \code{\linkS4class{PCAIDSNests}}. Both are
#' children of the \code{\linkS4class{AIDS}} class.
#'
#' @seealso \code{\link{linear}}, \code{\link{diversion}},
#'   \code{\link{CV}}, \code{\link{calcPriceDelta}}, \code{\link{calibrate}},
#'   \code{\link{supportedModels}}
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @references Epstein, Roy and  Rubinfeld, Daniel (2004).
#' \dQuote{Merger Simulation with Brand-Level Margin Data: Extending PCAIDS
#' with Nests.}
#' \emph{The B.E. Journal of Economic Analysis and Policy}, \bold{advances.4}(1), pp. 2.
#'
#' Epstein, Roy and Rubinfeld, Daniel (2004).
#' \dQuote{Effects of Mergers Involving Differentiated Products.}
#'
#' @examples
#' ## Repeatable starts for the three distinct AIDS calibration routes.
#' price_start <- rep(0, 3)
#' shares <- c(.2, .3, .5)
#' margins <- c(.33, .36, .44)
#' pre <- c("A", "B", "C")
#' post <- c("A", "A", "C")
#' aids_fit <- aids(shares, margins, prices = c(2.9, 3.4, 2.2),
#'   ownerPre = pre, ownerPost = post, priceStart = price_start)
#' pcaids_fit <- pcaids(shares, knownElast = -3, mktElast = -1,
#'   ownerPre = pre, ownerPost = post, priceStart = price_start)
#' nested_fit <- pcaids.nests(shares, margins = margins,
#'   knownElast = -3, mktElast = -1, nests = c("H", "L", "L"),
#'   ownerPre = pre, ownerPost = post, priceStart = price_start, nestsParmStart = .5)
#' calcPriceDelta(aids_fit)
#' calcPriceDelta(pcaids_fit)
#' calcPriceDelta(nested_fit)
#'
#' @include DiagnosticsMethods.R
NULL


#'@rdname AIDS-Functions
#'@export
aids <- function(shares,margins,prices,diversions,
                 ownerPre,ownerPost,
                 mktElast = NA_real_,
                 insideSize = NA_real_,
                 mcDelta=rep(0, length(shares)),
                 subset=rep(TRUE, length(shares)),
                 parmStart= rep(NA_real_,2),
                 priceStart=runif(length(shares)),
                 isMax=FALSE,
                 control.slopes,
                 control.equ,
                 labels=paste("Prod",1:length(shares),sep=""),
                 ...){



  if(missing(prices)){ prices <- rep(NA_real_,length(shares))}

  if(missing(diversions)){
    diversions <- tcrossprod(1/(1-shares),shares)
    diag(diversions) <- -1


  }



  ## Create AIDS container to store relevant data
  result <- new("AIDS",shares=shares,mcDelta=mcDelta,subset=subset,
                margins=margins, prices=prices, quantities=shares,  mktElast = mktElast,
                ownerPre=ownerPre,ownerPost=ownerPost, parmStart=parmStart, insideSize = insideSize,
                diversion=diversions,
                priceStart=priceStart,labels=labels)

  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }
  if(!missing(control.equ)){
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre  <- ownerToMatrix(result,TRUE)
  result@ownerPost <- ownerToMatrix(result,FALSE)

  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)

  ## Solve Non-Linear System for Price Changes
  result@priceDelta <- calcPriceDelta(result,isMax=isMax,subset=subset,...)


  ## Calculate marginal cost
  result@mcPre <-  calcMC(result,TRUE)
  result@mcPost <- calcMC(result,FALSE)


  ## Calculate Pre and Post merger equilibrium prices
  result@pricePre  <- calcPrices(result,TRUE)
  result@pricePost <- calcPrices(result,FALSE)


  return(result)
}


#'@rdname AIDS-Functions
#'@export
pcaids <- function(shares,knownElast,mktElast=-1,
                   prices,diversions,
                   ownerPre,ownerPost,
                   knownElastIndex=1,
                   insideSize = NA_real_,
                   mcDelta=rep(0, length(shares)),
                   subset=rep(TRUE, length(shares)),
                   priceStart=runif(length(shares)),
                   isMax=FALSE,
                   control.slopes,
                   control.equ,
                   labels=paste("Prod",1:length(shares),sep=""),
                   ...){



  if(missing(prices)){ prices <- rep(NA_real_,length(shares))}

  if(missing(diversions)){
    diversions <- tcrossprod(1/(1-shares),shares)
    diag(diversions) <- -1
  }

  ## Create PCAIDS container to store relevant data
  result <- new("PCAIDS",shares=shares,prices=prices,
                quantities=shares, margins=shares,mcDelta=mcDelta,
                subset=subset, insideSize = insideSize,
                knownElast=knownElast,mktElast=mktElast,
                ownerPre=ownerPre,ownerPost=ownerPost,
                knownElastIndex=knownElastIndex,
                diversion=diversions,
                priceStart=priceStart,labels=labels)

  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }
  if(!missing(control.equ)){
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre  <- ownerToMatrix(result,TRUE)
  result@ownerPost <- ownerToMatrix(result,FALSE)

  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)

  ## Solve Non-Linear System for Price Changes
  result@priceDelta <- calcPriceDelta(result,isMax=isMax,subset=subset,...)

  ## Calculate marginal cost
  result@mcPre <-  calcMC(result,TRUE)
  result@mcPost <- calcMC(result,FALSE)


  ## Calculate Pre and Post merger equilibrium prices
  ## These are equal to NA in pcaids
  result@pricePre  <- calcPrices(result,TRUE)
  result@pricePost <- calcPrices(result,FALSE)


  return(result)
}


#'@rdname AIDS-Functions
#'@export
pcaids.nests <- function(shares,margins,knownElast,mktElast=-1,
                         prices,ownerPre,ownerPost,
                         nests=rep(1,length(shares)),
                         knownElastIndex=1,
                         insideSize = NA_real_,
                         mcDelta=rep(0, length(shares)),
                         subset=rep(TRUE, length(shares)),
                         priceStart=runif(length(shares)),
                         isMax=FALSE,
                         nestsParmStart,
                         control.slopes,
                         control.equ,
                         labels=paste("Prod",1:length(shares),sep=""),
                         ...){

  if(is.factor(nests)){nests <- nests[,drop=TRUE] }
  else{nests <- factor(nests)}

  if(missing(nestsParmStart)){
    nNests <- nlevels(nests)
    nestsParmStart <- runif(nNests*(nNests -1)/2)
  }

  if(missing(prices)){ prices <- rep(NA_real_,length(shares))}

  diversions <- tcrossprod(1/(1-shares),shares);diag(diversions) <- -1.000000001 #'diversions' slot not used by pcaids.nests


  ## Create PCAIDS Nests  container to store relevant data
  result <- new("PCAIDSNests",shares=shares,
                prices=prices,
                quantities=shares,
                margins=margins,mcDelta=mcDelta,subset=subset,insideSize = insideSize,
                knownElast=knownElast,mktElast=mktElast,nests=nests,
                nestsParms=nestsParmStart, diversion=diversions,
                ownerPre=ownerPre,ownerPost=ownerPost,knownElastIndex=knownElastIndex,
                priceStart=priceStart,labels=labels)

  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }
  if(!missing(control.equ)){
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre  <- ownerToMatrix(result,TRUE)
  result@ownerPost <- ownerToMatrix(result,FALSE)

  ## Calculate Demand Slope Coefficients
  result <- calcSlopes(result)


  ## Solve Non-Linear System for Price Changes
  result@priceDelta <- calcPriceDelta(result,isMax=isMax,subset=subset,...)

  ## Calculate marginal cost
  result@mcPre <-  calcMC(result,TRUE)
  result@mcPost <- calcMC(result,FALSE)


  ## Calculate Pre and Post merger equilibrium prices
  result@pricePre  <- calcPrices(result,TRUE)
  result@pricePost <- calcPrices(result,FALSE)

  return(result)

}


