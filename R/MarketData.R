#' Beer prices and multiproduct ownership
#'
#' This hypothetical merger combines Budweiser (Bud) and Old Style in the
#' US beer market. Miller already sells both regular and light beer. The
#' example asks how each brewer sets prices when customers who switch
#' brands may still buy from the same brewer.
#'
#' Use \code{shares} for Logit and \code{revenueShares} for CES. Each set
#' of shares sums to one, leaving no outside share. Rounding can cause
#' small differences between the reported revenue shares and those
#' calculated from prices and unit shares. The model treats each of the two
#' residual categories as a separate firm.
#'
#' Under Logit, the share of departing Bud customers who choose Old Style
#' exceeds the share of departing Old Style customers who choose Bud. The
#' model predicts a larger percentage price increase for Bud. Compare
#' fitted and supplied margins before interpreting the results. A single
#' price coefficient may not fit all six margins.
#'
#' This hypothetical acquisition has no agency decision or decision date.
#'
#' @format A data frame with 6 rows and 7 columns.
#' \describe{
#'   \item{\code{product}}{Brand or residual category.}
#'   \item{\code{ownerPre}}{Firm before the hypothetical transaction.}
#'   \item{\code{prices}}{Price in dollars per ounce.}
#'   \item{\code{shares}}{Fraction of units sold.}
#'   \item{\code{revenueShares}}{Fraction of sales revenue.}
#'   \item{\code{margins}}{Proportional margin, (price minus marginal cost) divided by price.}
#'   \item{\code{ownerPost}}{Firm after Bud acquires Old Style.}
#' }
#' @source \insertCite{Epstein2004b;textual}{antitrust}, pp. 80--81 (prices, shares and
#' model-derived margins), as transcribed in the
#' \pkg{antitrust} Logit and CES examples. See \code{data-raw/markets.R} for transcription provenance.
#' @references \insertAllCited{}
#' @seealso \code{\link{calibrate}}, \code{\link{diversion}}, \code{\link{ces}}
#' @examples
#' fit <- with(beer, antitrust::calibrate("logit", "bertrand", prices = prices,
#'   shares = shares, margins = margins, ownerPre = ownerPre, labels = product))
#' cbind(supplied = beer$margins, fitted = calcMargins(fit))
#' result <- simulate(fit, counterfactual(ownership = beer$ownerPost))
#' 100 * calcPriceDelta(result)
"beer"

#' Procurement with one known supplier cost
#'
#' Bazaarvoice acquired PowerReviews in 2012. Both offered platforms that
#' retailers used to collect and display customer ratings and reviews. The
#' example asks how much more a retailer might pay for a contract after the
#' two platforms come under common ownership.
#'
#' Bidders 2 and 3 represent Bazaarvoice and PowerReviews. Only
#' Bazaarvoice's cost is available. The second-score Logit model uses win
#' frequencies and Bazaarvoice's dollar margin conditional on winning to
#' infer the other bidders' margins. Bidder 2 also sets the utility
#' normalization. For Nash bargaining, use \code{(prices - costs) / prices}
#' and supply the buyer's bargaining power separately.
#'
#' The model raises a warning because bidder 1's fitted margin exceeds its
#' payment, implying a negative marginal cost. Check that implication
#' before relying on the predictions. In the auction model, common
#' ownership raises the retailer's payment when either merging bidder wins,
#' even though win probabilities stay fixed.
#'
#' The second example uses the rounded values reported by Panhans and
#' Taragin. Their Bertrand specification combines the two other options and
#' uses a 34 percent margin for Bazaarvoice.
#'
#' In the Bazaarvoice case, a federal court found the completed acquisition
#' unlawful on January 8, 2014. Its December 2, 2014 final judgment required
#' divestiture.
#' \href{https://www.justice.gov/atr/case/us-v-bazaarvoice-inc}{DOJ case}.
#'
#' @format A data frame with 4 rows and 6 columns.
#' \describe{
#'   \item{\code{product}}{Bidder label.}
#'   \item{\code{ownerPre}}{Independent supplier identifier.}
#'   \item{\code{ownerPost}}{Supplier identifier under common ownership of Bazaarvoice and PowerReviews.}
#'   \item{\code{prices}}{Average payment in dollars conditional on winning.}
#'   \item{\code{costs}}{Marginal cost in dollars, \code{NA} where unknown.}
#'   \item{\code{shares}}{Fraction of contracts won.}
#' }
#' @source \insertCite{miller2014;textual}{antitrust}, backup materials as transcribed in the antitrust second-score
#' Logit example. See \code{data-raw/markets.R} for transcription provenance.
#' The comparison is from \insertCite{panhans2022;textual}{antitrust},
#' Section 5, Table 1. For the published study see \insertCite{panhans2023;textual}{antitrust}.
#' @references \insertAllCited{}
#' @seealso \code{\link{auction2nd.logit}}, \code{\link{bargaining.logit}}
#' @examples
#' # Check the negative-cost warning against the implied costs.
#' auction_fit <- with(procurement, antitrust::calibrate("logit", "auction2nd",
#'   prices = prices, shares = shares, margins = prices - costs,
#'   ownerPre = ownerPre, labels = product, normIndex = 2))
#' cbind(known = procurement$costs, implied = calcMC(auction_fit))
#' result <- simulate(auction_fit, counterfactual(ownership = procurement$ownerPost))
#' calcPriceDelta(result, levels = TRUE)
#'
#' # Panhans and Taragin (2022), Table 1. Use the reported rounded values.
#' p <- c(154000, 84080, 37183)
#' b <- antitrust::calibrate("logit", "bertrand", prices = p, shares = c(.40, .28, .32),
#'   margins = c(.34, NA, NA), ownerPre = 1:3,
#'   labels = c("Bazaarvoice", "PowerReviews", "Self/Other"))
#' 100 * calcPriceDelta(simulate(b, counterfactual(ownership = c(1, 1, 3))))
"procurement"

#' Philadelphia National Bank deposit market
#'
#' Philadelphia National Bank proposed to acquire Girard Trust Corn
#' Exchange Bank. The two banks competed for deposits in Philadelphia. The
#' example uses 1960 data to estimate how the merger could affect the
#' interest rates they paid depositors.
#'
#' The data list 39 banks in order of deposits. The merger assigns Girard
#' Trust Corn Exchange Bank to Philadelphia National Bank. The attributes
#' \code{acquirer} and \code{target} identify the banks' original holding
#' companies. The \code{insideSize} attribute gives total deposits at the
#' 39 banks in dollars.
#'
#' The example retains the historical assumption that the outside option
#' accounts for 46.362 percent of the market. It uses all 39 accounting
#' markdown ratios to fit a common deposit-rate coefficient under Logit
#' demand and Bertrand competition for inputs. Compare the fitted and
#' accounting markdowns for the two merging banks to assess the fit.
#' A negative change in basis points means depositors receive a lower rate.
#' The \dQuote{Deposit rates in the Philadelphia National Bank example}
#' section of \code{vignette("Models", package = "antitrust")} compares
#' these results with a BLP specification with supplied rate coefficients.
#'
#' The Supreme Court ruled against the proposed merger on June 17, 1963. The
#' district court entered final judgment on July 16, 1963. The parties had
#' proposed consolidating under PNB's charter. The example models a single
#' deposit rate at the consolidated bank as an alternative to keeping both rates.
#' \href{https://www.justice.gov/atr/legacy-antitrust-judgment-the-philadelphia-national-bank-et-al}{DOJ case},
#' \href{https://tile.loc.gov/storage-services/service/ll/usrep/usrep374/usrep374321/usrep374321.pdf}{Supreme Court opinion}.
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
#' @source \insertCite{conduct;textual}{antitrust}, Philadelphia banking application.
#' Philadelphia in 1960, event 1 in the mergerBayes replication data.
#' For a public application see the
#' \href{https://oligopod.github.io/antitrustBayes/articles/pnb-merger.html}{antitrustBayes PNB guide}.
#' See \code{data-raw/pnb.R} in the source repository for the extraction.
#' @references \insertAllCited{}
#' @seealso \code{\link{calibrate}}, \code{\link{calcMargins}}, \code{\link{calcPriceDelta}}
#' @examples
#' s0 <- .46362
#' banks <- with(pnb, antitrust::calibrate("logit", "bertrand", prices = prices,
#'   shares = (1 - s0) * quantities / sum(quantities), margins = margins,
#'   ownerPre = ownerPre, labels = bank, output = FALSE,
#'   insideSize = attr(pnb, "insideSize")))
#' deal <- simulate(banks, counterfactual(ownership = pnb$ownerPost))
#' parties <- pnb$ownerPre %in% c(attr(pnb, "acquirer"), attr(pnb, "target"))
#' # Rates are in percentage points. Multiply a level change by 100 to get basis points.
#' data.frame(bank = pnb$bank[parties], accounting = pnb$margins[parties],
#'   fitted = calcMargins(banks, level = FALSE)[parties],
#'   rateChangeBp = 100 * calcPriceDelta(deal, levels = TRUE)[parties],
#'   row.names = NULL)
#' # One bank quotes one rate to depositors. Compare with the two retained rates.
#' integrated <- simulate(banks, counterfactual(ownership = pnb$ownerPost, combine = TRUE))
#' rates <- calcPrices(integrated, preMerger = FALSE)
#' replacement <- setdiff(names(rates), pnb$bank)
#' c(calcPrices(deal, preMerger = FALSE)[parties], rates[replacement])
#' # Annual depositor harm in millions of dollars. Rates are in percentage points.
#' c(two_offers = CV(deal), one_offer = CV(integrated)) / 100 / 1e6
"pnb"
