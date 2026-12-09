#' @title (Capacity Constrained) 2nd Price Auction Model
#' @name Auction2ndCap-Functions
#' @aliases Auction2ndCap auction2nd.cap
#'
#' @description Suppose a buyer can either purchase a unit from one of k
#'   suppliers or supply it herself. The lowest bid below the reserve wins,
#'   but the payment depends on the next lowest bid and the reserve. This
#'   function uses seller margins and available price or purchase information
#'   to calibrate the bidder cost distribution. It then predicts payments
#'   and purchase probabilities after a merger or change in capacity.
#' @param capacities A length k vector of firm capacities OR capacity shares.
#' @param margins Length-k proportional bidder margins, with \code{NA}
#'   for unavailable moments where permitted.
#' @param prices A length-k vector of product prices. Prices may be NA.
#' @param reserve A length 1 vector equal to the buyer's reserve
#' price. Default is NA.
#' @param shareInside A length 1 vector equal to the probability that the
#' buyer does not select the outside option. Default is NA.
#' @param sellerCostCDF A length 1 character vector indicating which
#' probability distribution will be used  to model bidder cost
#' draws. Possible options are "punif", "pexp", "pweibull", "pgumbel",
#' "pfrechet". Default is "punif".
#' @param ownerPre A length k factor whose values
#' indicate which firms are present in the market pre-merger.
#' @param ownerPost A length k factor whose values
#' indicate which firms are present in the market post-merger.
#' @param mcDelta A vector of length k where each element equals the
#' proportional change in a firm's capacity  due to
#' the merger. Default is 0, which assumes that the merger does not
#' affect any products' capacity.
#' @param constrain.reserve If TRUE, the buyer's post-merger optimal
#' reserve price is assumed to equal the buyer's pre-merger optimal
#' reserve price. If FALSE, the buyer re-calculates her optimal reserve
#' price post-merger. The default is TRUE.
#' @param parmsStart A vector of starting values for calibrated parameters. See below
#' for more details.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters passed to
#' the calibration routine optimizer (typically the \code{calcSlopes} method).
#' @param labels A k-length vector of labels. Default is "Firm", where
#' \sQuote{#} is a number between 1 and the length of \sQuote{capacities}.
#' @param ... Additional options to feed to either \code{\link[stats]{optim}} or \code{\link[stats]{constrOptim}}.
#'
#' @details Each bidder privately observes the cost at which it can supply
#' the buyer. If F is the common distribution for one unit of capacity, a
#' bidder with capacity K draws its lowest available cost from the
#' distribution \eqn{1-(1-F(c))^K}. Greater capacity therefore increases
#' the chance of making the lowest bid. The buyer's reserve caps the payment
#' it will make. When no bid meets the reserve, the buyer supplies itself.
#'
#' Prices conditional on winning, seller margins, the reserve and the
#' probability of purchase provide information about the cost distribution.
#' The exponential distribution requires one parameter, the uniform, Weibull
#' and Gumbel distributions two, and the Frechet distribution three.
#' Sufficient independent information is needed for the distribution chosen
#' and for the reserve if it is unknown. The fitted reserve also reveals the
#' value of self-supply under the assumption that the buyer chose it
#' optimally. By default the same reserve applies after the merger. With
#' \code{constrain.reserve = FALSE}, the buyer may choose a new one.
#'
#' The merged bidder pools the capacities assigned to its ID. Conditional
#' on a purchase, its win probability is its share of adjusted capacity.
#' Multiplying by the probability of purchase gives its unconditional win
#' probability. The expected payment reported for each bidder is conditional
#' on that bidder winning, so a bidder with zero capacity has no such
#' payment. Results retain the original row order. Each surviving bidder
#' must keep its ID on one original row, and acquired rows have missing
#' outcomes.
#'
#' @section Calibration equations:
#' Let \eqn{F_\theta(c)} be the cost probability evaluated by the
#' selected distribution and \eqn{f_\theta(c)} its density function.
#' Bidder i has capacity \eqn{t_i}, total capacity is
#' \eqn{T=\sum_i t_i}, and the buyer's reserve is r. The distribution
#' of a bidder's lowest cost, the purchase probability and the
#' unconditional probability of winning are
#' \deqn{G_i(c)=1-[1-F_\theta(c)]^{t_i},\qquad
#' Q(r)=1-[1-F_\theta(r)]^T,\qquad W_i(r)=\frac{t_i}{T}Q(r).}
#'
#' Write \eqn{S(c)=1-F_\theta(c)} and let L and U be the
#' distribution bounds. With \eqn{u=\min(r,U)}, the expected cost and
#' profit contributions per procurement opportunity are
#' \deqn{C_i(r)=\int_L^u c\,t_i f_\theta(c)S(c)^{T-1}\,dc,\qquad
#' \Pi_i(r)=\int_L^u \left[S(c)^{T-t_i}-S(c)^T\right]dc.}
#' Dividing their sum by the win probability gives the fitted price
#' conditional on winning. The fitted proportional margin is the
#' conditional profit divided by that price.
#' \deqn{\hat p_i=\frac{C_i(r)+\Pi_i(r)}{W_i(r)},\qquad
#' \hat m_i=\frac{\Pi_i(r)}{C_i(r)+\Pi_i(r)}.}
#' The same moments apply to all cost families. For observed margins
#' \eqn{m_i}, conditional prices \eqn{p_i}, and purchase frequency
#' \eqn{Q_{\mathrm{obs}}}, the fit minimizes
#' \deqn{\sum_i(m_i-\hat m_i)^2+\sum_i(1-\hat p_i/p_i)^2+
#' (Q_{\mathrm{obs}}-Q(r))^2.}
#' Missing residuals are omitted. The fit holds a supplied reserve fixed
#' and otherwise estimates it together with \eqn{\theta}.
#'
#' The parameter order and probability calls for the five choices are
#' \describe{
#'   \item{\code{punif}}{Lower and upper cost bounds. Its probability on
#'     that interval is \eqn{(c-L)/(U-L)}.}
#'   \item{\code{pexp}}{Rate \eqn{\lambda}. On nonnegative costs its
#'     probability is \eqn{1-\exp(-\lambda c)}.}
#'   \item{\code{pweibull}}{Shape k and scale \eqn{\lambda}. On
#'     nonnegative costs its probability is
#'     \eqn{1-\exp[-(c/\lambda)^k]}.}
#'   \item{\code{pgumbel}}{Location and scale, with bounds
#'     \eqn{(-\infty,\infty)}. The call uses \code{lower.tail = FALSE}.}
#'   \item{\code{pfrechet}}{Location, scale and shape, with the
#'     fitted location as the lower bound. The call uses
#'     \code{lower.tail = FALSE}.}
#' }
#' The first three calls use \code{lower.tail = TRUE}. For Gumbel and
#' Frechet, the probability and density functions must be available to
#' the caller because the constructor looks them up by name.
#'
#' At an interior reserve with positive density, the buyer's implied
#' self-supply value v is recovered from
#' \deqn{v=r+\frac{\sum_i[S(r)^{T-t_i}-S(r)^T]}
#' {T f_\theta(r)S(r)^{T-1}}.}
#' Reserve reoptimization minimizes expected buyer cost,
#' \eqn{v[1-Q(r)]+\sum_i[C_i(r)+\Pi_i(r)]}, using the fitted value v.
#'
#' @return \code{auction2nd.cap} returns an instance of class
#' \code{\linkS4class{Auction2ndCap}}.
#'
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}, with code
#' contributed by Michael Sandfort and Nathan Miller
#'
#' @references Keith Waehrer and  Perry, Martin (2003).
#' \dQuote{The Effects of Mergers in Open Auction Markets},
#' \emph{Rand Journal of Economics}, \bold{34(2)}, pp. 287-304.
#'
#' @examples
#' # A acquires B. The reserve and the bounds of the uniform costs are unknown.
#' result <- auction2nd.cap(
#'   capacities = c(.65, .30, .05), prices = c(3.89, 3.79, 3.74),
#'   margins = c(.228, .209, .197), reserve = NA, shareInside = .67,
#'   sellerCostCDF = "punif", ownerPre = c("A", "B", "C"),
#'   ownerPost = c("A", "A", "C"), labels = c("A", "B", "C")
#' )
#' # Expected payment conditional on buying from a bidder.
#' calcExpectedPrice(result)
#' calcExpectedPrice(result, preMerger = FALSE)
#'
#' @seealso \code{\link{calcExpectedPrice}}, \code{\link{calcOptimalReserve}},
#'   \code{\link{calcPrices}}, \code{\link{calcProducerSurplus}},
#'   \code{\link{auction2nd.logit}}, \code{\link{calibrate}}
#' @include AIDSFunctions.R
NULL


## Create Constructor Function
#'@rdname Auction2ndCap-Functions
#'@export
auction2nd.cap <- function(capacities, margins,prices,reserve=NA,shareInside=NA,
                           sellerCostCDF=c("punif","pexp","pweibull","pgumbel","pfrechet"),
                           ownerPre,ownerPost,
                           mcDelta=rep(0,length(capacities)),
                           constrain.reserve=TRUE, parmsStart,
                           control.slopes,
                           labels=as.character(ownerPre),...
){


  sellerCostCDF <- match.arg(sellerCostCDF)
  lower.tail    <- TRUE
  sellerCostPDF <- match.fun(paste("d",substring(sellerCostCDF,2),sep=""))

  if(is.na(reserve)){reserve <- NA_real_}
  if(is.na(shareInside)){shareInside <- NA_real_}

  if (missing(parmsStart)){
    avgPrice =  mean(prices,na.rm=TRUE)
    minPrice =  min(prices,na.rm=TRUE)
    maxPrice =  max(prices,na.rm=TRUE)


    if(identical(sellerCostCDF,"punif")){
      if(maxPrice > minPrice){
        parmsStart <- sellerCostBounds <- c(minPrice,maxPrice)} #uniform on price range
      else{parmsStart <- sellerCostBounds <- c(1e-20,maxPrice)}
    }
    else if(identical(sellerCostCDF,"pexp")){parmsStart=1/avgPrice; }
    else if(identical(sellerCostCDF,"pweibull")){ parmsStart=c(avgPrice,avgPrice)}
    else if(identical(sellerCostCDF,"pgumbel")){parmsStart=c(avgPrice,sqrt(avgPrice)) }
    else if(identical(sellerCostCDF,"pfrechet")){parmsStart=c(0,sqrt(avgPrice),2) }


    if(is.na(reserve) || missing(reserve)){
      parmsStart<-c(maxPrice,parmsStart)
    }
  }

  ##remove any names from parmStart
  names(parmsStart) <- NULL

  if(identical(sellerCostCDF,"punif")){sellerCostBounds <- parmsStart[-1]}
  else if(identical(sellerCostCDF,"pexp")){sellerCostBounds=c(0,Inf)}
  else if(identical(sellerCostCDF,"pweibull")){ sellerCostBounds=c(0,Inf)}
  else if(identical(sellerCostCDF,"pgumbel")){ sellerCostBounds=c(-Inf,Inf) ;lower.tail=FALSE}
  else if(identical(sellerCostCDF,"pfrechet")){ sellerCostBounds=c(parmsStart[2],Inf) ; lower.tail=FALSE}



  result <- new("Auction2ndCap",capacities=capacities,
                margins=margins,
                prices=prices,
                reserve=reserve,
                shareInside=shareInside,
                sellerCostCDF=sellerCostCDF,
                sellerCostCDFLowerTail=lower.tail,
                sellerCostBounds=sellerCostBounds,
                sellerCostPDF=sellerCostPDF,
                ownerPre=ownerPre,ownerPost=ownerPost,
                mcDelta=mcDelta,
                parmsStart=parmsStart,
                labels=labels)

  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }

  ## Calibrate seller cost parameters
  result                 <- calcSellerCostParms(result,...)

  ## Calibrate buyer cost parameter
  result@buyerValuation       <- calcBuyerValuation(result)

  ## Compute pre- and post-merger reserves
  result@reservePre      <- calcOptimalReserve(result,preMerger=TRUE) #Find Buyer Reserve pre-merger
  if(constrain.reserve){ result@reservePost <- result@reservePre}
  else{result@reservePost     <- calcOptimalReserve(result,preMerger=FALSE)} #Find Buyer Reserve post-merger

  ## Compute equilbrium prices
  result@pricePre         <- calcPrices(result,preMerger=TRUE,exAnte=FALSE)
  result@pricePost        <- calcPrices(result,preMerger=FALSE,exAnte=FALSE)

  ## Compute equilibrium marginal costs
  result@mcPre            <- calcMC(result,preMerger=TRUE,exAnte=FALSE)
  result@mcPost           <- calcMC(result,preMerger=FALSE,exAnte=FALSE)

  return(result)
}
