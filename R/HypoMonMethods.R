#' @title Hypothetical monopolist and monopsonist price tests
#' @name defineMarketTools-methods
#' @docType methods
#' @aliases HypoMonTest HypoMonTest,ANY-method HypoMonTest,Bertrand-method HypoMonTest,Cournot-method calcPricesHypoMon calcPricesHypoMon,ANY-method calcPricesHypoMon,AIDS-method calcPricesHypoMon,Linear-method calcPricesHypoMon,LogLin-method calcPricesHypoMon,Logit-method calcPricesHypoMon,LogitCap-method calcPricesHypoMon,Auction2ndLogit-method calcPricesHypoMon,Cournot-method calcPriceDeltaHypoMon calcPriceDeltaHypoMon,ANY-method calcPriceDeltaHypoMon,AIDS-method calcPriceDeltaHypoMon,Bertrand-method calcPriceDeltaHypoMon,Cournot-method diversionHypoMon diversionHypoMon,ANY-method diversionHypoMon,AIDS-method diversionHypoMon,Bertrand-method
#'
#' @description Evaluate the price response of a hypothetical monopolist or
#'   monopsonist controlling a candidate set of products or plants.
#' @param object A fitted model with a supported hypothetical-monopolist price method.
#' @param prodIndex One-based product indices for a Bertrand candidate coalition.
#'   In the Cournot test, one product index identifies the market whose price
#'   is tested.
#' @param plantIndex One-based row indices of plants under common control in a
#'   general Cournot test.
#' @param ssnip A scalar proportional threshold with absolute value at most 1.
#'   Defaults to \code{0.05} for an output-market price increase and
#'   \code{-0.05} for an input-market price decrease.
#' @param hmg Either \code{"2023"} (default) or \code{"2010"}. Determines
#'   which products or plants must meet the coalition or price condition.
#' @param ... Method-specific arguments passed to the price calculation where supported.
#'
#' @details The coalition maximizes its combined surplus while holding outside
#'   prices (Bertrand) or outside plant quantities for the selected product
#'   (Cournot) at pre-merger levels. The test uses the coalition designated
#'   by the indices, which can differ from the merger described by the model.
#'   It checks an optimum's proportional price change rather than the
#'   profitability of a mandated uniform price change.
#'
#'   With \code{hmg = "2023"}, the Bertrand test checks any coalition
#'   product. With \code{hmg = "2010"}, it checks changed ownership
#'   rows to identify merging-party products and uses those products'
#'   price changes. For the 2010 calculation supply a merger result
#'   and include a merging-party product or plant in the coalition.
#'   Every candidate Cournot plant must produce the selected product at
#'   baseline. A 2010 candidate with no merging-party member raises an error.
#'   In general Cournot, the price condition applies to one product market.
#'
#'   Equality meets the threshold. A negative input-market change denotes
#'   a rate decrease from a positive baseline. For zero or negative
#'   baseline rates the proportional change is missing. If no eligible
#'   product passes and an eligible change is missing, the test returns NA.
#'   Compare price levels with \code{calcPricesHypoMon()} in that case.
#'   Supported input Logit models allow signed rates by default. A simulation
#'   requiring positive rates retains that restriction for this calculation.
#'   Capacity-constrained Logit holds rival prices fixed and enforces
#'   the candidate products' capacities. Rival volumes can change at those
#'   prices. The 2023 Guidelines also address worsening terms other than price.
#'
#'   \code{calcPricesHypoMon()} returns price levels.
#'   \code{calcPriceDeltaHypoMon()} returns changes relative to the predicted
#'   baseline; its AIDS method directly solves proportional price changes.
#'   General Bertrand \code{diversionHypoMon()} evaluates the
#'   price-weighted quantity diversion matrix at the hypothetical prices of
#'   coalition members and the original prices of the others. The AIDS
#'   method takes no \code{prodIndex} and returns baseline quantity
#'   diversion using \code{diversion(object, revenue = FALSE)}.
#' @return \code{HypoMonTest()} returns a logical scalar.
#'   \code{calcPricesHypoMon()} and \code{calcPriceDeltaHypoMon()} return
#'   coalition prices or proportional changes; for the one-product Cournot
#'   test the quantity-setting coalition yields one market price.
#'   \code{diversionHypoMon()} returns a product-by-product matrix with
#'   origins in rows and destinations in columns.
#' @seealso \code{\link{diversion}}, \code{\link{calcPriceDelta}},
#'   \code{\link{hhi}}
#' @references U.S. Department of Justice and Federal Trade Commission,
#'   \emph{Horizontal Merger Guidelines}, 2010, section 4.1.1.
#'   \url{https://www.justice.gov/atr/horizontal-merger-guidelines-08192010}
#'
#'   U.S. Department of Justice and Federal Trade Commission,
#'   \emph{Merger Guidelines}, 2023, section 4.3.A.
#'   \url{https://www.justice.gov/atr/merger-guidelines/tools/market-definition}
#' @examples
#' fit <- calibrate("logit", "bertrand",
#'   prices = c(2, 2.2, 2.5), shares = c(.35, .25, .20),
#'   margins = c(.40, .35, .30), ownerPre = c("A", "B", "C"),
#'   insideSize = 100)
#' merged <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' # Control products A and B while holding the price of C fixed.
#' 100 * calcPriceDeltaHypoMon(merged, prodIndex = 1:2)
#' HypoMonTest(merged, prodIndex = 1:2, ssnip = .05, hmg = "2023")
#' @include PlotMethods.R
#' @keywords methods
NULL

setGeneric (
  name= "HypoMonTest",
  def=function(object,...){standardGeneric("HypoMonTest")}
)

setGeneric (
  name= "calcPricesHypoMon",
  def=function(object,...){standardGeneric("calcPricesHypoMon")}
)


setGeneric (
  name= "diversionHypoMon",
  def=function(object,...){standardGeneric("diversionHypoMon")}
)


setGeneric (
  name= "calcPriceDeltaHypoMon",
  def=function(object,...){standardGeneric("calcPriceDeltaHypoMon")}
)


.hmt_indices <- function(index, count, name, single = FALSE) {
  if (missing(index) || !is.numeric(index) || !length(index) ||
      (single && length(index) != 1L) || any(!is.finite(index)) ||
      any(index != trunc(index) | index < 1 | index > count) || anyDuplicated(index)) {
    stop("'", name, "' must contain ", if (single) "one index" else "distinct indices",
         " between 1 and ", count)
  }
}

.hmt_eligible <- function(object, candidate, hmg) {
  if (hmg == "2023") return(rep(TRUE, length(candidate)))
  parties <- rowSums(abs(object@ownerPost - object@ownerPre)) > 0
  eligible <- parties[candidate]
  if (!any(eligible)) stop("The 2010 candidate must include a merging-party product or plant.")
  eligible
}

.hmt_threshold <- function(changes, ssnip, output) {
  if (!is.numeric(ssnip) || length(ssnip) != 1L || !is.finite(ssnip) || abs(ssnip) > 1) {
    stop("'ssnip' must be a finite proportional threshold between -1 and 1")
  }
  any(if (output) changes >= ssnip else changes <= ssnip)
}

.hmt_price_change <- function(prices, baseline) {
  valid <- is.finite(baseline) & baseline > 0
  changes <- prices
  changes[] <- NA_real_
  changes[valid] <- prices[valid] / baseline[valid] - 1
  if (any(!valid)) warning("Proportional HMT changes require positive baseline prices. Compare levels with calcPricesHypoMon().")
  changes
}

#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f = "HypoMonTest", signature = "Bertrand",
  definition = function(object, prodIndex, ssnip = ifelse(object@output, .05, -.05),
                        hmg = c("2023", "2010"), ...) {
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")
    eligible <- .hmt_eligible(object, prodIndex, match.arg(hmg))
    changes <- calcPriceDeltaHypoMon(object, prodIndex, ...)
    .hmt_threshold(changes[eligible], ssnip, object@output)
  }
)

#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f = "HypoMonTest", signature = "Cournot",
  definition = function(object, plantIndex, prodIndex, ssnip = ifelse(object@output, .05, -.05),
                        hmg = c("2023", "2010"), ...) {
    .hmt_indices(plantIndex, nrow(object@quantityPre), "plantIndex")
    .hmt_indices(prodIndex, ncol(object@quantityPre), "prodIndex", single = TRUE)
    .hmt_eligible(object, plantIndex, match.arg(hmg))
    changes <- calcPriceDeltaHypoMon(object, prodIndex = prodIndex, plantIndex = plantIndex, ...)
    .hmt_threshold(changes, ssnip, object@output)
  }
)

#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "Cournot",
  definition=function(object,plantIndex,prodIndex){
    
    
    .hmt_indices(plantIndex, nrow(object@quantityPre), "plantIndex")
    .hmt_indices(prodIndex, ncol(object@quantityPre), "prodIndex", single = TRUE)
    if (!all(object@productsPre[plantIndex, prodIndex])) {
      stop("Each candidate plant must produce the selected product in the baseline market.")
    }
    quantities <- object@quantityPre
    fixed <- sum(quantities[-plantIndex, prodIndex], na.rm = TRUE)
    price <- function(q) {
      total <- fixed + sum(q)
      if (object@demand[prodIndex] == "linear") {
        object@intercepts[prodIndex] + object@slopes[prodIndex] * total
      } else {
        exp(object@intercepts[prodIndex]) * total^object@slopes[prodIndex]
      }
    }
    cost <- function(q) {
      object@quantityPre[plantIndex, prodIndex] <- q
      variable_cost <- sum(calcVC(object, preMerger = TRUE)[plantIndex])
      surplus <- price(q) * sum(q) - variable_cost
      if (object@output) -surplus else surplus
    }

    # Other product lines continue to use their baseline quantities.
    other <- rowSums(quantities[plantIndex, -prodIndex, drop = FALSE], na.rm = TRUE)
    cap <- pmax(0, object@capacitiesPre[plantIndex] - other)
    initial <- pmin(quantities[plantIndex, prodIndex], cap)
    solution <- stats::nlminb(initial, cost, lower = 0, upper = cap)
    if (solution$convergence != 0) stop("Cournot HMT optimization: ", solution$message)
    priceHM <- stats::setNames(price(solution$par), object@labels[[2]][prodIndex])
    return(priceHM)


  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "Linear",
  definition=function(object,prodIndex){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")

    nprods <- length(prodIndex)
    intercept <- object@intercepts
    slopes <- object@slopes
    mc <- object@mcPre[prodIndex]
    pricePre <- object@pricePre

    calcMonopolySurplus <- function(priceCand){


      pricePre[prodIndex] <- priceCand
      quantityCand <- intercept + as.vector(slopes %*% pricePre)

      surplus <- (priceCand-mc)*quantityCand[prodIndex]

      return(sum(surplus))
    }

    ##Find starting value that always meets boundary conditions
    ##Note: if nprods=1, need to use a more accurate optimizer.

    if(nprods > 1){

      if(det(slopes)!=0){startParm <- as.vector(solve(slopes) %*% (1 - intercept ))}
      else{startParm <- rep(0,nprods)}


      priceConstr <- pricePre
      priceConstr[prodIndex] <- 0

      maxResult <- constrOptim(startParm[prodIndex],calcMonopolySurplus,
                               grad=NULL,
                               ui=slopes[prodIndex,prodIndex],
                               ci=-intercept[prodIndex] - as.vector(slopes %*% priceConstr)[prodIndex],
                               control=list(fnscale=-1))

      pricesHM <- maxResult$par
    }


    else{

      upperB <- -(intercept[prodIndex] + sum(pricePre[-prodIndex]*slopes[prodIndex,-prodIndex]))/slopes[prodIndex,prodIndex]

      maxResult <- optimize(calcMonopolySurplus,c(0,upperB),maximum = TRUE)
      pricesHM <- maxResult$maximum
    }

    #priceDelta <- pricesHM/pricePre[prodIndex] - 1
    #names(priceDelta) <- object@labels[prodIndex]
    names(pricesHM) <- object@labels[prodIndex]

    return(pricesHM)


  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "Logit",
  definition=function(object,prodIndex){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    mc       <- object@mcPre[prodIndex]
    pricePre <- object@pricePre
    output <- object@output
    outSign <- ifelse(output,1,-1)

    expenditure_demand <- methods::is(object, "CES") && !methods::is(object, "Auction2ndCES")
    retention <- getRetention(object, TRUE)[prodIndex]
    calcMonopolySurplus <- function(priceCand){

      pricePre[prodIndex] <- priceCand #keep prices of products not included in HM fixed at premerger levels
      object@pricePre     <- pricePre
      # Unit Logit shares count sales per buyer. CES demand instead
      # gives units per dollar as expenditure share divided by price.
      sales <- calcShares(object, TRUE, revenue = expenditure_demand)[prodIndex]
      if (expenditure_demand) sales <- sales / priceCand
      sum(outSign * retention * (priceCand - mc) * sales)
    }


    signed <- !output && !methods::is(object, "CES") &&
      !identical(attr(object, "antitrust_price_domain", exact = TRUE), "positive")
    if (signed && !is.na(object@normIndex) &&
        all(which(.cv_pre_subset(object, NULL)) %in% prodIndex)) {
      stop("A closed input Logit market with all suppliers in the coalition has no finite unrestricted rate optimum.")
    }
    maxResult <- optim(pricePre[prodIndex],calcMonopolySurplus,
                       method = "L-BFGS-B", lower = if (signed) -Inf else .Machine$double.eps,
                       control=list(fnscale=-1))

    if (maxResult$convergence != 0) stop("HMT price optimization: ", maxResult$message)
    pricesHM <- maxResult$par

    #priceDelta <- pricesHM/pricePre[prodIndex] - 1
    #names(priceDelta) <- object@labels[prodIndex]
    names(pricesHM) <- object@labels[prodIndex]

    return(pricesHM)

  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "LogLin",
  definition=function(object,prodIndex){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    mc <- object@mcPre[prodIndex]
    pricePre <- object@pricePre
    output <- object@output
    outSign <- ifelse(output,1,-1)

    calcMonopolySurplus <- function(priceCand){

      pricePre[prodIndex] <- priceCand
      object@pricePre     <- pricePre
      quantityCand        <- calcQuantities(object,TRUE)


      surplus             <- outSign*(priceCand-mc)*quantityCand[prodIndex]


      return(sum(surplus))
    }


    minResult <- optim(object@prices[prodIndex],calcMonopolySurplus,
                       method = "L-BFGS-B",lower = 0,
                       control=list(fnscale=-1))

    pricesHM <- minResult$par

    #priceDelta <- pricesHM/pricePre[prodIndex] - 1
    #names(priceDelta) <- object@labels[prodIndex]
    names(pricesHM) <- object@labels[prodIndex]

    return(pricesHM)

  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "AIDS",
  definition=function(object,prodIndex,...){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    priceDeltaHM <- calcPriceDeltaHypoMon(object,prodIndex,...)

    prices <- object@prices[prodIndex] * (1 + priceDeltaHM)


    return(prices)

  })


# Invert Logit in unnormalized choice weights x. With rival rates fixed,
# coalition shares are x / (rest + sum(x)); capacity constraints are linear.
.hmt_cap_prices <- function(object, products) {
  pre <- object@pricePre[products]
  s0 <- calcShares(object, TRUE, revenue = FALSE)[products]
  closed <- !is.na(object@normIndex) && all(which(.cv_pre_subset(object, NULL)) %in% products)
  rest <- if (closed) 0 else 1 - sum(s0)
  alpha <- object@slopes$alpha
  mc <- object@mcPre[products]
  retention <- getRetention(object, TRUE)[products]
  cap <- object@capacitiesPre[products] / object@mktSize
  output <- object@output
  positive <- output || identical(attr(object, "antitrust_price_domain", exact = TRUE), "positive") ||
    identical(object@control.equ$price_domain, "positive")
  if (closed && (output || !positive)) {
    stop("A closed market has no finite unrestricted price optimum for the full coalition.")
  }
  if (any(s0 <= 0 | cap <= 0)) stop("A finite Logit price requires positive shares and capacity.")
  at_zero <- if (positive) s0 * exp(-alpha * pre) else numeric(length(pre))
  prices <- function(x) pre + log(x / s0) / alpha
  direction <- if (output) -1 else 1
  cost <- function(x) direction * sum(retention * x * (prices(x) - mc)) / (rest + sum(x))
  gradient <- function(x) (direction * retention * (prices(x) - mc + 1 / alpha) -
                             cost(x)) / (rest + sum(x))

  cap <- pmin(cap, 1)
  unit <- diag(length(products))
  finite <- cap < 1
  ui <- rbind(unit, (cap - unit)[finite, , drop = FALSE])
  ci <- c(numeric(length(pre)), -cap[finite] * rest)
  if (output) {
    # Lower weights raise output prices and reduce all candidate quantities.
    start <- pmin(s0, cap * rest, at_zero) / 2
    bounded <- is.finite(at_zero)
    ui <- rbind(ui, -unit[bounded, , drop = FALSE])
    ci <- c(ci, -at_zero[bounded])
  } else {
    # Choose total weight T with floor_i < x_i < cap_i*T and sum(x) = T-rest.
    floor <- at_zero
    ci[seq_along(pre)] <- floor
    lower <- max(rest + sum(floor), floor / cap)
    upper <- if (sum(cap) < 1) rest / (1 - sum(cap)) else Inf
    if (closed && sum(cap) == 1) {
      rates <- prices(cap * max(floor / cap))
      return(stats::setNames((rates - min(rates)) + .Machine$double.eps, object@labels[products]))
    }
    if (lower >= upper) stop("No interior coalition allocation satisfies the rate and capacity bounds.")
    total <- if (is.infinite(upper)) lower + max(1, lower) else (lower + upper) / 2
    room <- cap * total - floor
    start <- floor + room * ((total - rest - sum(floor)) / sum(room))
  }
  optimum <- constrOptim(start, cost, gradient, ui, ci, method = "BFGS",
                         control = list(reltol = 1e-13))
  if (optimum$convergence != 0) stop("HMT capacity optimization: ", optimum$message)
  rates <- prices(optimum$par)
  if (positive) rates <- pmax(rates, .Machine$double.eps)
  stats::setNames(rates, object@labels[products])
}

#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "LogitCap",
  definition=function(object,prodIndex,...){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    .hmt_cap_prices(object, prodIndex)
  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPricesHypoMon",
  signature= "Auction2ndLogit",
  definition=function(object,prodIndex){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    ownerMon <- object@ownerPre
    ownerMon[prodIndex,] <- 0
    ownerMon[,prodIndex] <- 0
    ownerMon[prodIndex,prodIndex] <- 1

    object@ownerPre <- ownerMon

    pricesHM <- calcPrices(object,preMerger=TRUE)
    pricesHM <- pricesHM[prodIndex]
    names(pricesHM) <- object@labels[prodIndex]

    return(pricesHM)

  })

#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "diversionHypoMon",
  signature= "Bertrand",
  definition=function(object,prodIndex,...){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")

    object@pricePre[prodIndex] <- calcPricesHypoMon(object,prodIndex,...)

    return(diversion(object,preMerger=TRUE,revenue=TRUE))



  }
)


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "diversionHypoMon",
  signature= "AIDS",
  definition=function(object){

    return(diversion(object,revenue=FALSE))

  })


## Use the Hypothetical Monopolist Test to determine whether a candidate market satisfies a SSNIP.
#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPriceDeltaHypoMon",
  signature= "Bertrand",
  definition=function(object,prodIndex,...){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")


    pricesHM <-  calcPricesHypoMon(object,prodIndex,...)

    pricesDelta <- .hmt_price_change(pricesHM, object@pricePre[prodIndex])

    return(pricesDelta)

  })


#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPriceDeltaHypoMon",
  signature= "Cournot",
  definition=function(object,prodIndex,plantIndex,...){
    
    
    pricesHM <-  calcPricesHypoMon(object,prodIndex=prodIndex,plantIndex=plantIndex,...)
    
    pricesDelta <- .hmt_price_change(pricesHM, object@pricePre[prodIndex])
    
    return(pricesDelta)
    
  })



#'@rdname defineMarketTools-methods
#'@export
setMethod(
  f= "calcPriceDeltaHypoMon",
  signature= "AIDS",
  definition=function(object,prodIndex,...){
    .hmt_indices(prodIndex, length(object@shares), "prodIndex")

    # Evaluate the candidate at baseline costs, retention and outside prices.
    priceDeltaOld <- numeric(length(object@shares))
    object@mcDelta[] <- 0
    retention <- getRetention(object, TRUE)
    object <- setRetention(object, retentionPost = retention)

    ##Define system of FOC as a function of priceDelta
    FOC <- function(priceDelta){

      priceCand <- priceDeltaOld
      priceCand[prodIndex] <- priceDelta
      object@priceDelta <- exp(priceCand)-1

      shareCand <-  calcShares(object,FALSE)
      elastCand <-  elast(object,FALSE)
      marginCand <- calcMargins(object,FALSE)

      elastCand <-   elastCand[prodIndex,prodIndex,drop=FALSE]
      shareCand <-   shareCand[prodIndex]
      marginCand <-  marginCand[prodIndex]

      thisFOC <- shareCand * retention[prodIndex] + as.vector(t(elastCand) %*% (retention[prodIndex]*shareCand*marginCand))
      return(thisFOC)

    }



    ## Find price changes that set FOCs equal to 0
    minResult <- BBsolve(object@priceStart[prodIndex],FOC,quiet=TRUE,...)

    if(minResult$convergence != 0){warning("'calcPricesHypoMon' nonlinear solver may not have successfully converged. 'BBsolve' reports: '",minResult$message,"'")}


    deltaPrice <- (exp(minResult$par)-1)

    names(deltaPrice) <- object@labels[prodIndex]

    return(deltaPrice)

  })
