#' Beer prices and multiproduct ownership
#'
#' Suppose the owner of Bud acquires Old Style. Miller already sells two
#' products, so its pricing decisions account for switching between them.
#'
#' Use \code{shares} for Logit and \code{revenueShares} for CES. Both sum
#' to one, so the example has no outside share. The original rounded series
#' can differ slightly from shares calculated using the displayed prices.
#' The two residual categories each act as a separate firm.
#'
#' Compare the two merging products. A larger fraction of customers leaving Bud switch to
#' Old Style than vice versa under Logit. The predicted percentage price
#' increase is larger for Bud. Compare fitted and supplied margins before
#' interpreting the estimates. A single price coefficient need not fit all six.
#'
#' @format A data frame with 6 rows and 7 columns.
#' \describe{
#'   \item{\code{product}}{Brand or residual category.}
#'   \item{\code{ownerPre}}{Firm before the hypothetical transaction.}
#'   \item{\code{prices}}{Price per unit in the original example.}
#'   \item{\code{shares}}{Fraction of units sold.}
#'   \item{\code{revenueShares}}{Fraction of sales revenue.}
#'   \item{\code{margins}}{Proportional margin, (price minus marginal cost) divided by price.}
#'   \item{\code{ownerPost}}{Firm after Bud acquires Old Style.}
#' }
#' @source Epstein and Rubinfeld (2004), p. 80, as transcribed in the
#' \pkg{antitrust} Logit and CES examples (revision e6ca9d5).
#' @seealso \code{\link{calibrate}}, \code{\link{diversion}}, \code{\link{ces}}
#' @examples
#' fit <- with(beer, calibrate("logit", "bertrand", prices = prices,
#'   shares = shares, margins = margins, ownerPre = ownerPre, labels = product))
#' cbind(supplied = beer$margins, fitted = calcMargins(fit))
#' result <- simulate(fit, counterfactual(ownership = beer$ownerPost))
#' 100 * calcPriceDelta(result)
"beer"

#' Procurement with one known supplier cost
#'
#' Four bidders compete for a contract. Only bidder 2 reports a cost.
#' What happens to the winning payments if bidders 2 and 3 merge?
#'
#' The second-score Logit model uses win frequencies and the conditional
#' dollar margin of bidder 2 to infer the remaining margins. The reference
#' bidder fixes the utility normalization. For Nash bargaining, use
#' \code{(prices - costs) / prices} and supply buyer bargaining power separately.
#'
#' Expect a warning. The implied margin for bidder 1 exceeds its payment,
#' so its fitted marginal cost is negative. Check this implication before
#' relying on the payment predictions. Common ownership raises payments
#' when either merging bidder wins, even though win probabilities stay fixed.
#'
#' @format A data frame with 4 rows and 6 columns.
#' \describe{
#'   \item{\code{product}}{Bidder label.}
#'   \item{\code{ownerPre}}{Independent supplier identifier.}
#'   \item{\code{ownerPost}}{Supplier identifier after the hypothetical merger.}
#'   \item{\code{prices}}{Average payment in dollars conditional on winning.}
#'   \item{\code{costs}}{Marginal cost in dollars, \code{NA} where unknown.}
#'   \item{\code{shares}}{Fraction of contracts won.}
#' }
#' @source Nathan H. Miller (2014), Modeling the effects of mergers in procurement,
#' \emph{International Journal of Industrial Organization}, 37, 201--208.
#' Backup materials as used in the \pkg{antitrust} second-score Logit
#' example (revision e6ca9d5).
#' @seealso \code{\link{auction2nd.logit}}, \code{\link{bargaining.logit}}
#' @examples
#' # Check the negative-cost warning against the implied costs.
#' auction_fit <- with(procurement, calibrate("logit", "auction2nd",
#'   prices = prices, shares = shares, margins = prices - costs,
#'   ownerPre = ownerPre, labels = product, normIndex = 2))
#' cbind(known = procurement$costs, implied = calcMC(auction_fit))
#' result <- simulate(auction_fit, counterfactual(ownership = procurement$ownerPost))
#' calcPriceDelta(result, levels = TRUE)
"procurement"

#' Philadelphia National Bank deposit market
#'
#' Banks compete for deposits by offering interest rates. Depositors supply
#' an input to banks, so lower rates reduce what depositors receive.
#'
#' The 39 banks are sorted by deposits. The merger assigns Girard Trust
#' Corn Exchange Bank to Philadelphia National Bank. The attributes
#' \code{acquirer} and \code{target} give their original holding company IDs.
#' The \code{insideSize} attribute gives total inside deposits in dollars.
#'
#' Choose the outside share separately. The example retains the historical
#' assumption of 46.362 percent and supplies two equally weighted depositor
#' types with rate coefficients 0.7 and 1.3. The observed accounting margins
#' are not used to estimate these parameters. Negative changes in basis points
#' mean that depositors receive lower rates.
#'
#' @format A data frame with 39 rows and 6 columns.
#' \describe{
#'   \item{\code{bank}}{Bank name.}
#'   \item{\code{ownerPre}}{Premerger top holder RSSD ID, stored as text.}
#'   \item{\code{ownerPost}}{Postmerger holder ID under the proposed acquisition.}
#'   \item{\code{prices}}{Annual deposit interest divided by total deposits, in percentage points.}
#'   \item{\code{quantities}}{Total deposits in millions of dollars.}
#'   \item{\code{margins}}{Operating input markdown divided by the deposit rate. This ratio can exceed one.}
#' }
#' @source Philadelphia in 1960, event 1 in the
#' \href{https://github.com/luciu5/mergerBayes/tree/ca3820039e63121473316b6f3a4e53a4d5263657}{mergerBayes banking application}.
#' See \code{data-raw/pnb.R} in the source repository for the extraction.
#' @seealso \code{\link{specify}}, \code{\link{calcPriceDelta}}, \code{\link{calcBLPintegration}}
#' @examples
#' s0 <- .46362
#' banks <- with(pnb, specify("blp", "bertrand", prices = prices,
#'   shares = (1 - s0) * quantities / sum(quantities),
#'   ownerPre = ownerPre, labels = bank, output = FALSE,
#'   parameters = list(alpha = 1, sigma = .3, sigmaNest = .9),
#'   integration = "provided", draws = c(-1, 1), integrationWeights = c(.5, .5)))
#' deal <- simulate(banks, counterfactual(ownership = pnb$ownerPost))
#' parties <- pnb$ownerPre %in% c(attr(pnb, "acquirer"), attr(pnb, "target"))
#' 100 * calcPriceDelta(deal, levels = TRUE)[parties]
"pnb"
