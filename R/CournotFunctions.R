#' @title Multi-product Cournot/Stackelberg Calibration and Merger Simulation With Linear or Log-Linear Demand
#' @name Cournot-Functions
#' @aliases cournot stackelberg
#' @description Simulate a merger between firms that operate one or more
#'   plants. In each market, all plants sell a homogeneous product at a
#'   common price. A Cournot firm chooses how much to produce at each plant,
#'   taking the quantities its rivals produce as given. A Stackelberg leader
#'   anticipates the followers' response to its output. In the arguments
#'   below, k counts product markets and n counts plants.
#' @param prices A length-k vector of product prices.
#' @param quantities An n x k matrix of product quantities.
#' All quantities must either be positive, or if the product is not produced by a plant, NA.
#' @param margins An n x k  matrix of product margins. All margins must
#' be between 0 and 1, or NA.
#' @param demand A length-k character vector of inverse-demand types,
#'   \code{"linear"} or \code{"log"}. Each column is a homogeneous
#'   product market. Plants choose the quantities in their rows.
#' @param cost A length n character vector equal to "linear" if a plant's
#' marginal cost curve is assumed to be linear or "constant" if a plant's marginal curve
#' is assumed to be constant. Returns an error if a multi-plant firm with constant marginal costs
#' does not have capacity constraints.
#' @param isLeaderPre An n x k logical matrix equal to TRUE if a firm is
#' a "leader" pre-merger for a particular product and FALSE otherwise.
#' Default is FALSE, which is equivalent to \code{cournot}.
#' @param isLeaderPost An n by k logical matrix. A true entry designates the
#' plant's firm as a leader in that product market after the merger. By default the pre-merger roles carry over.
#' @param mcfunPre a length n list of functions that calculate a plant's
#' pre-merger marginal cost. If empty (the default), assumes  quadratic costs.
#' @param mcfunPost a length n list of functions that calculate a plant's
#' post-merger marginal cost. If empty (the default), equals \sQuote{mcfunPre}
#' @param vcfunPre a length n list of functions that calculate a plant's
#' pre-merger variable cost. If empty (the default), assumes quadratic variable costs.
#' @param vcfunPost a length n list of functions that calculate a plant's
#' post-merger variable cost. If empty (the default), equals \sQuote{vcfunPre}
#' @param dmcfunPre a length n list of functions that calculate the derivative
#' of a plant's pre-merger marginal cost. If empty (the default),
#' assumes  quadratic variable costs.
#' @param dmcfunPost Post-merger derivatives of plant marginal cost, in the
#' same order as \code{dmcfunPre}.
#' @param capacitiesPre A length n numeric vector of pre-merger
#' plant capacities. Default is Inf.
#' @param capacitiesPost A length n numeric vector of post-merger
#' plant capacities. Default \sQuote{capacitiesPre}.
#' @param productsPre An n x k  matrix that equals TRUE if pre-merger,
#' a plant produces a product. Default is TRUE if 'quantities' is not NA.
#' @param productsPost An n x k  matrix that equals TRUE if post-merger,
#' a plant produces a product. Default equals \sQuote{productsPre}.
#' @param ownerPre EITHER a vector of length n whose values
#' indicate which plants are commonly owned pre-merger OR
#' an n x n matrix of pre-merger ownership shares.
#' @param ownerPost EITHER a vector of length n whose values
#' indicate which plants will be commonly owned after the merger OR
#' an n x n matrix of post-merger ownership shares.
#' @param mktElast A length k vector of product elasticities. Default is a length k vector of NAs
#' @param output A length 1 logical vector equal to TRUE if merger simulates an output, FALSE 
#' if merger simulates an input. Default is TRUE.
#' @param mcDelta A length n vector where each element equals the
#' proportional change in a firm's marginal costs due to
#' the merger. Default is 0, which assumes that the merger does not
#' affect any products' marginal cost.
#' @param quantityStart Starting quantities in column-major plant-by-product
#'   order, defaulting to \code{as.vector(quantities)}.
#' @param control.slopes A list of  \code{\link[stats]{optim}}  control parameters
#' passed to the calibration routine optimizer
#' (typically the \code{calcSlopes} method).
#' @param control.equ Solver controls. \code{tol} and \code{maxit} govern the
#' scaled equilibrium equations. Additional controls apply to the
#' \code{\link[BB]{BBsolve}} fallback.
#' @param labels A list with 2 elements. The first element is a
#' vector of firm names, while the second element is a vector of products names.
#' Default is \sQuote{O1:On}, and \sQuote{P1:Pk}.
#' @param ... Additional options to feed to the solver. See below.
#'
#' @details The price and total quantity in each market give one point on
#' its inverse demand curve. To learn its slope, supply a market elasticity
#' or a margin for at least one plant selling the product. Under Cournot
#' competition, the value of an extra unit sold depends on the price decline
#' on all units the firm already sells in that market. A plant at capacity
#' need not satisfy the same equality as one free to expand production.
#'
#' A Stackelberg leader also accounts for the change in its followers'
#' output when it expands. A firm can lead in one product market and follow
#' in another. Use the pre- and post-merger role matrices to specify who
#' moves first in each market.
#'
#' The cost functions are indexed by plant. The first argument to a supplied
#' marginal cost function is the vector of that plant's quantities, one
#' entry per product market. The corresponding variable cost function gives
#' the cost of that output, and Stackelberg calculations also use derivatives
#' of marginal cost. With the built-in costs, \code{cost} chooses constant
#' or linear marginal cost for each plant.
#'
#' Calibration and simulation account for how followers respond jointly
#' to a leader's output. With two independent constant-cost followers and
#' linear inverse demand, each cuts output by one third of an extra unit
#' produced by the leader. A follower at a strictly binding capacity has
#' no such adjustment in a single market.
#'
#' The solver constrains quantities to be nonnegative and each plant's
#' total output to stay within capacity. A binding capacity can leave
#' marginal revenue above physical marginal cost. Use
#' \code{\link{checkEquilibrium}} to inspect the local conditions. A solution
#' need not be globally optimal across different follower regimes.
#' @return \code{cournot} returns an instance of class \code{\linkS4class{Cournot}}.
#' \code{stackelberg} returns an instance of class \code{\linkS4class{Stackelberg}}.
#' @author Charles Taragin \email{ctaragin+antitrustr@gmail.com}
#' @seealso \code{\link{logit.cournot}}, \code{\link{ces.cournot}},
#'   \code{\link{calcQuantities}}, \code{\link{calcMC}},
#'   \code{\link{cmcr.cournot}}, \code{\link{calibrate}}, \code{\link{simulate}}
#' @references Froeb, L. and Werden, G. (1998). A robust test for
#'   consumer welfare enhancing mergers among sellers of a homogeneous
#'   product. \emph{Economics Letters}, 58, 367--369.
#'
#' @examples
#' # Three plants supply one product at a common price.
#' price <- 7.19175044
#' quantities <- matrix(c(3.19633353, 3.75221762, 4.28444707), ncol = 1)
#' margins <- matrix(c(.11111111, .13043478, .14893617), ncol = 1)
#' owners <- c("A", "B", "C")
#' merged_owners <- c("A", "A", "C")
#' result <- cournot(price, quantities, margins = margins,
#'   ownerPre = owners, ownerPost = merged_owners)
#' calcPrices(result, preMerger = FALSE)
#'
#' # C leads before the merger. Both firms choose output simultaneously after it.
#' result_leader <- stackelberg(price, quantities, margins = margins,
#'   ownerPre = owners, ownerPost = merged_owners,
#'   isLeaderPre = matrix(c(FALSE, FALSE, TRUE), ncol = 1),
#'   isLeaderPost = matrix(TRUE, nrow = 3, ncol = 1))
#' calcPrices(result_leader, preMerger = FALSE)
#'
#' @include CMCRCournotFunctions.R

#'@rdname Cournot-Functions
#'@export
cournot <- function(prices,quantities,
                    margins = matrix(NA_real_ , nrow(quantities),ncol(quantities)),
                    demand = rep("linear",length(prices)),
                    cost   =   rep("linear",nrow(quantities)),
                    mcfunPre=list(),
                    mcfunPost=mcfunPre,
                    vcfunPre=list(),
                    vcfunPost=vcfunPre,
                    capacitiesPre = rep(Inf,nrow(quantities)),
                    capacitiesPost = capacitiesPre,
                    productsPre=!is.na(quantities),
                    productsPost=productsPre,
                    ownerPre,ownerPost,
                    output=TRUE,
                    mktElast = rep(NA_real_, length(prices)),
                    mcDelta =rep(0,nrow(quantities)),
                    quantityStart=as.vector(quantities),
                    control.slopes,
                    control.equ,
                    labels,
                    ...
){

  shares <- as.vector(quantities/sum(quantities))



  if(missing(labels)){
    if(is.null(dimnames(quantities))){
      rname <- paste0("O",1:nrow(quantities))
      cname <- paste0("P",1:ncol(quantities))
    }
    else{rname <- rownames(quantities)
    cname <- colnames(quantities)
    }
    labels <- list(rname,cname)

  }

  result <- new("Cournot",prices=prices, quantities=quantities,margins=margins,
                shares=shares,mcDelta=mcDelta, subset= rep(TRUE,length(shares)), demand = demand, cost=cost,
                mcfunPre=mcfunPre, mcfunPost=mcfunPost,vcfunPre=vcfunPre, vcfunPost=vcfunPost,
                capacitiesPre=capacitiesPre,capacitiesPost=capacitiesPost,
                ownerPre=ownerPre, output=output,
                mktElast = mktElast,productsPre=productsPre,productsPost=productsPost,
                ownerPost=ownerPost, quantityStart=quantityStart,labels=labels)


  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }

  
  if(!missing(control.equ)){
    result@control.equ <- control.equ
  }
  
  ## Convert ownership vectors to ownership matrices
  result@ownerPre  <- ownerToMatrix(result,TRUE)
  result@ownerPost <- ownerToMatrix(result,FALSE)

  ## Calculate Demand Slope Coefficients and Intercepts
  result <- calcSlopes(result)


  result@quantityPre  <- calcQuantities(result, preMerger = TRUE,...)
  result@quantityPost <- calcQuantities(result,preMerger = FALSE,...)

  result@pricePre  <- calcPrices(result, preMerger = TRUE)
  result@pricePost <- calcPrices(result,preMerger = FALSE)

  return(result)

}

#'@rdname Cournot-Functions
#'@export
stackelberg <- function(prices,quantities,margins,
                        demand = rep("linear",length(prices)),
                        cost   =   rep("linear",nrow(quantities)),
                        isLeaderPre = matrix(FALSE,ncol = ncol(quantities), nrow= nrow(quantities)),
                        isLeaderPost= isLeaderPre,
                        mcfunPre=list(),
                        mcfunPost=mcfunPre,
                        vcfunPre=list(),
                        vcfunPost=vcfunPre,
                        dmcfunPre=list(),
                        dmcfunPost=dmcfunPre,
                        capacitiesPre = rep(Inf,nrow(quantities)),
                        capacitiesPost = capacitiesPre,
                        productsPre=!is.na(quantities),
                        productsPost=productsPre,
                        ownerPre,ownerPost,
                        output=TRUE,
                        mcDelta =rep(0,nrow(quantities)),
                        quantityStart=as.vector(quantities),
                        control.slopes,
                        control.equ,
                        labels,
                        ...
){

  shares <- as.vector(quantities/sum(quantities))



  if(missing(labels)){
    if(is.null(dimnames(quantities))){
      rname <- paste0("O",1:nrow(quantities))
      cname <- paste0("P",1:ncol(quantities))
    }
    else{rname <- rownames(quantities)
    cname <- colnames(quantities)
    }
    labels <- list(rname,cname)

  }

  result <- new("Stackelberg",prices=prices, quantities=quantities,margins=margins,
                shares=shares,mcDelta=mcDelta, subset= rep(TRUE,length(shares)), demand = demand, cost = cost,
                mcfunPre=mcfunPre, mcfunPost=mcfunPost,vcfunPre=vcfunPre, vcfunPost=vcfunPost,
                dmcfunPre=dmcfunPre, dmcfunPost=dmcfunPost, isLeaderPre = isLeaderPre, isLeaderPost = isLeaderPost,
                ownerPre=ownerPre,output=output,productsPre=productsPre,productsPost=productsPost,
                capacitiesPre=capacitiesPre,capacitiesPost=capacitiesPost,
                ownerPost=ownerPost, quantityStart=quantityStart,labels=labels)


  if(!missing(control.slopes)){
    result@control.slopes <- control.slopes
  }

  
  if(!missing(control.equ)){
    result@control.equ <- control.equ
  }

  ## Convert ownership vectors to ownership matrices
  result@ownerPre  <- ownerToMatrix(result,TRUE)
  result@ownerPost <- ownerToMatrix(result,FALSE)

  ## Calculate Demand Slope Coefficients and Intercepts
  result <- calcSlopes(result)


  result@quantityPre  <- calcQuantities(result, preMerger = TRUE,...)
  result@quantityPost <- calcQuantities(result,preMerger = FALSE,...)

  result@pricePre  <- calcPrices(result, preMerger = TRUE)
  result@pricePost <- calcPrices(result,preMerger = FALSE)

  return(result)

}

