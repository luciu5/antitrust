#' Pennzoil and Quaker State merger
#'
#' Pennzoil acquired Quaker State in 1998, bringing two leading US motor oil
#' brands under common ownership. The data cover conventional oil sold for
#' passenger cars. Store brands provide a comparison for tracking changes in
#' the two brands' retail prices.
#'
#' The example takes the volume-share heading of Table 1 literally. The text
#' calls these revenue shares. For that interpretation, use shares directly
#' as expenditure shares. Private label is one composite rival. Market
#' elasticity is assumed to be -1. The OLS demand estimates are benchmarks,
#' not known population elasticities. Compare the private-label-adjusted log
#' price changes with the paper's difference-in-differences estimates.
#'
#' The transaction closed on December 30, 1998. The cited filing gives the
#' closing date. No separate public FTC or DOJ decision was identified.
#' \href{https://www.sec.gov/Archives/edgar/data/1068044/000091205702025114/a2082628zdefm14a.txt}{SEC filing}.
#'
#' @format A data frame with 7 rows. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{prices} are dollars per quart and \code{shares} are Table 1 shares.
#' \code{ownElasticity} is the estimated own-price elasticity.
#' \code{effect} is the estimated log price effect relative to private label
#' (missing for that control). The \code{elasticities} attribute gives the
#' OLS AIDS matrix with quantity brands in rows and price brands in columns.
#' @source Weinberg and Hosken (2008), Using Mergers to Test a Model of Oligopoly,
#' October 15 draft, Tables 1 and 2, Appendix A, Table 1.
#' \url{https://www.ftc.gov/sites/default/files/documents/public_events/first-annual-microeconomics-conference/mweinberg.pdf}
#' @seealso \code{\link{calibrate}}, \code{\link{pcaids}}
#' @examples
#' d <- motorOil
#' i <- match("Pennzoil", d$product)
#' w <- with(d, prices * shares)
#' fit <- with(d, calibrate("pcaids", "bertrand", prices = prices,
#'   shares = w / sum(w), ownerPre = ownerPre, labels = product,
#'   knownElast = ownElasticity[i], knownElastIndex = i, mktElast = -1))
#' result <- simulate(fit, counterfactual(ownership = d$ownerPost))
#' change <- log1p(calcPriceDelta(result))
#' 100 * cbind(estimate = d$effect, predicted = change - change[d$product == "Private"])
"motorOil"

#' Log Cabin and Mrs. Butterworth merger
#'
#' In 1997 Aurora Foods, which owned Mrs. Butterworth, bought Log Cabin from
#' Kraft. The deal combined two of the three leading US pancake syrup brands.
#' Shoppers could still switch to Aunt Jemima, regional brands or store
#' brands.
#'
#' The example takes the volume-share heading of Table 1 literally. The text
#' calls these revenue shares. For that interpretation, use shares directly
#' as expenditure shares. Private label is one composite rival. Market
#' elasticity is assumed to be -1. The OLS demand estimates are benchmarks,
#' not known population elasticities. Compare the private-label-adjusted log
#' price changes with the paper's difference-in-differences estimates.
#'
#' Aurora acquired the business in July 1997. The cited filing gives the
#' acquisition month. No separate public FTC or DOJ decision was identified.
#' \href{https://www.sec.gov/Archives/edgar/data/1060024/0000950131-01-000261.txt}{SEC filing}.
#'
#' @format A data frame with 5 rows. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{prices} are dollars per pint and \code{shares} are Table 1 shares.
#' \code{ownElasticity} is the estimated own-price elasticity.
#' \code{effect} is the estimated log price effect relative to private label
#' (missing for that control). The \code{elasticities} attribute gives the
#' OLS AIDS matrix with quantity brands in rows and price brands in columns.
#' @source Weinberg and Hosken (2008), Using Mergers to Test a Model of Oligopoly,
#' October 15 draft, Tables 1 and 2, Appendix A, Table 7.
#' \url{https://www.ftc.gov/sites/default/files/documents/public_events/first-annual-microeconomics-conference/mweinberg.pdf}
#' @seealso \code{\link{calibrate}}, \code{\link{pcaids}}
#' @examples
#' d <- pancakeSyrup
#' i <- match("LogCabin", d$product)
#' w <- with(d, prices * shares)
#' fit <- with(d, calibrate("pcaids", "bertrand", prices = prices,
#'   shares = w / sum(w), ownerPre = ownerPre, labels = product,
#'   knownElast = ownElasticity[i], knownElastIndex = i, mktElast = -1))
#' result <- simulate(fit, counterfactual(ownership = d$ownerPost))
#' change <- log1p(calcPriceDelta(result))
#' 100 * cbind(estimate = d$effect, predicted = change - change[d$product == "Private"])
"pancakeSyrup"

#' T-Mobile, Sprint and DISH entry
#'
#' T-Mobile and Sprint were two of four national US wireless carriers when
#' they merged in 2020. The remedy aimed to help DISH become a fourth network
#' operator. The estimated price effect depends on whether DISH would have
#' entered without the merger.
#'
#' The example uses the T-Mobile markup proxy and market elasticity -0.3.
#' It solves for the magnitude of the logit price coefficient and outside
#' share before adding a Sprint-like entrant. Compare the same final prices
#' with two baselines. DISH enters only with the merger in the first comparison
#' and operates in both states in the second. Neither comparison estimates
#' the likelihood of entry. No cost savings or divestitures are assumed.
#'
#' On April 1, 2020, a federal court entered the DOJ settlement requiring
#' divestitures to DISH.
#' \href{https://www.justice.gov/atr/case/us-et-al-v-deutsche-telekom-ag-et-al}{DOJ case}.
#'
#' @format A four-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{prices} are monthly revenue per user in dollars in 2016 Q4.
#' \code{connections} are reported market fractions at year-end 2016.
#' \code{shares} normalize these fractions over the four carriers.
#' \code{margins} are EBITDA per subscriber divided by price, an accounting proxy.
#' @source Caradonna, Miller and Sheu (2021), Mergers, Entry, and Consumer Welfare,
#' July 30 draft, Section 4 and Appendix D.2, using FCC data.
#' \url{https://www.ftc.gov/system/files/documents/public_events/1588356/millercaradonnasheu_updated.pdf}
#' @seealso \code{\link{specify}}, \code{\link{entrant}}
#' @examples
#' d <- mobileWireless
#' j <- match("TMobile", d$product)
#' k <- match("Sprint", d$product)
#' b <- 0.3 / weighted.mean(d$prices, d$shares)
#' a <- (1 / (d$prices[j] * d$margins[j]) - b * d$shares[j]) / (1 - d$shares[j])
#' outside <- b / a
#' fit <- with(d, specify("logit", "bertrand", prices = prices,
#'   ownerPre = ownerPre, labels = product, priceOutside = 0,
#'   parameters = list(alpha = -a,
#'     meanval = log(shares * (1 - outside) / outside) + a * prices)))
#' cbind(proxy = d$margins, fitted = calcMargins(fit))
#' dish <- entrant("DISH", meanval = coef(fit)$meanval[k], cost = calcMC(fit)[k])
#' entry <- simulate(fit, counterfactual(entry = dish))
#' both <- simulate(fit, counterfactual(ownership = c(Sprint = "TMobile"), entry = dish))
#' after <- calcPrices(both, FALSE)[c(j, k)]
#' 100 * cbind(induced = after / d$prices[c(j, k)] - 1,
#'   present = after / calcPrices(entry, FALSE)[c(j, k)] - 1)
"mobileWireless"

#' AT&T and MCI long-distance services
#'
#' Werden and Froeb studied a hypothetical merger of AT&T and MCI, then the
#' two largest US long-distance telephone carriers. A customer facing a
#' higher MCI rate could switch to AT&T, Sprint or a smaller carrier. Joint
#' ownership would let the merged firm retain some of those customers.
#'
#' The two rounded margins were reconstructed from a logit model.
#' Use one to check recovery of the other. The exercise checks internal
#' consistency, not independent evidence on costs. The published comparison
#' uses a market elasticity of -0.7 and reports price increases of 4.86
#' and 26.12 percent for AT&T and MCI. Rounding affects calibration.
#'
#' This hypothetical merger has no agency decision or decision date.
#'
#' @format A six-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{prices} are dollars per unit, \code{quantities} are billions of units,
#' \code{shares} are normalized quantities and \code{margins} are proportional
#' margins, missing where unavailable.
#' @source Werden and Froeb (1994), The Effects of Mergers in Differentiated Products
#' Industries: Logit Demand and Merger Policy. Inputs from Froeb, Pittman,
#' Taragin, Tschantz and Werden, Economics at the Antitrust Division:
#' 2017--2018, Figure 2.
#' @seealso \code{\link{calibrate}}
#' @examples
#' d <- longDistance
#' fit <- with(d, calibrate("logit", "bertrand", variant = "alm",
#'   prices = prices, shares = shares, ownerPre = ownerPre, labels = product,
#'   margins = ifelse(product == "ATT", margins, NA_real_), mktElast = -0.7))
#' cbind(reference = d$margins, fitted = calcMargins(fit))
#' 100 * calcPriceDelta(simulate(fit, counterfactual(ownership = d$ownerPost)))
"longDistance"

#' Bunge and Viterra canola crushing
#'
#' Bunge and Viterra operated plants in Western Canada that process canola
#' seed into oil and meal. Their merger brought previously competing plants
#' under common ownership. The study asks how an expansion of Viterra's
#' capacity would change the merger's effect on the amount processors earn
#' per tonne.
#'
#' The model price is the crush margin in dollars per tonne. Linear inverse
#' demand has an intercept of 300 and a baseline margin of 80. The implied
#' elasticity is -80/220. The planned expansion is a scenario, not an
#' observation of 2025 output. The published postmerger margins are 83.44
#' and 88.07 dollars per tonne.
#'
#' Canada approved the acquisition subject to conditions on January 9, 2025
#' (Order in Council P.C. 2025-0002). Transport Canada announced the decision
#' on January 14, 2025.
#' \href{https://orders-in-council.canada.ca/attachment.php?attach=46591&lang=en}{Order in Council},
#' \href{https://www.canada.ca/en/transport-canada/news/2025/01/government-of-canada-announces-approval-of-bunge-global-sas-acquisition-of-viterra-limited.html}{Transport Canada}.
#'
#' @format A twelve-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{scenario} identifies the capacity plan. \code{quantities} are 90 percent
#' of annual capacity in millions of tonnes.
#' @source Gray, Nolan and Slade (2024), The Economic Impact of the Proposed
#' Bunge-Viterra (BV) Merger on the Grain Sector in Western Canada:
#' A Preliminary Assessment, Tables 7 and 8.
#' @seealso \code{\link{cournot}}
#' @examples
#' sapply(split(canola, canola$scenario), function(d) {
#'   result <- with(d, cournot(80, matrix(quantities, ncol = 1),
#'     mktElast = -80 / 220, ownerPre = ownerPre, ownerPost = ownerPost))
#'   unname(calcPrices(result, preMerger = FALSE))
#' })
"canola"

#' United and Imperial refined sugar shipments
#'
#' US Sugar agreed to acquire Imperial Sugar, a rival supplier of refined
#' sugar. United Sugars marketed US Sugar's output, so the example combines
#' United and Imperial. The choice of geographic market affects how often the
#' two suppliers are likely to compete for the same orders.
#'
#' Rounded shipment shares do not sum to one. Treating them as win
#' probabilities and pooling imports are illustrative assumptions. The
#' example uses a normalized payment of 100 and an assumed dollar markup
#' of 10. It cannot recover the trial simulation based on state shares and
#' confidential margins. Zeros may represent small positive shares.
#'
#' A federal court declined to block the acquisition on September 23, 2022. The
#' Third Circuit affirmed on July 13, 2023.
#' \href{https://www.justice.gov/atr/case/us-v-united-states-sugars-co-et-al}{DOJ case},
#' \href{https://www2.ca3.uscourts.gov/opinarch/222806p.pdf}{Appeals opinion}.
#'
#' @format A twelve-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{narrow} and \code{broad} give the reported 2021 shares by hundredweight.
#' @source Dov Rothman (2022), United States v. United States Sugar Corporation,
#' trial exhibit, Tables 10 and 14. For the auction model see Miller (2014),
#' Modeling the effects of mergers in procurement.
#' \url{https://www.justice.gov/atr/media/1259126/dl}
#' @seealso \code{\link{procurement}}
#' @examples
#' d <- subset(refinedSugar, narrow > 0)
#' fit <- with(d, calibrate("logit", "auction2nd", shares = narrow / sum(narrow),
#'   prices = rep(100, nrow(d)), margins = ifelse(product == "United", 10, NA_real_),
#'   ownerPre = ownerPre, labels = product, normIndex = 1))
#' calcPriceDelta(simulate(fit, counterfactual(ownership = d$ownerPost)), levels = TRUE)
"refinedSugar"

#' Post and TreeHouse private-label cereal concentration bounds
#'
#' Post sought to buy TreeHouse Foods' private-label breakfast cereal
#' business. Retailers often choose a single manufacturer to supply a
#' store-brand version of a particular cereal. The FTC alleged that the deal
#' would combine the two largest US suppliers of these cereals.
#'
#' The complaint redacts individual shares. The example constructs two
#' hypothetical markets with four firms ordered as TreeHouse, Post,
#' Gilster-Mary Lee and a residual competitor. Passing both bounds does
#' not identify the price effects or the confidential market shares.
#'
#' The parties announced abandonment on January 13, 2020. The FTC dismissed its
#' complaint on January 16, 2020.
#' \href{https://www.ftc.gov/legal-library/browse/cases-proceedings/191-0128-post-holdings-inc-matter}{FTC case}.
#'
#' @format A one-row data frame with strict lower bounds for the postmerger index
#' (\code{postHHI}) and the increase (\code{deltaHHI}), both in HHI points.
#' @source FTC (2019), Post Holdings and TreeHouse Foods, Docket 9388,
#' Administrative Complaint, paragraphs 26--28. Sweeting, Balan, Kreisle,
#' Panhans and Raval (2020), Economics at the FTC: Fertilizer, Consumer
#' Complaints, and Private Label Cereal, \doi{10.1007/s11151-020-09792-w}.
#' @seealso \code{\link{HHI}}
#' @examples
#' screen <- function(s) {
#'   post <- HHI(s, c(1, 1, 2, 3))
#'   with(cerealBounds, post > postHHI && post - HHI(s) > deltaHHI)
#' }
#' screen(c(.45, .30, .15, .10))
#' screen(c(.32, .28, .23, .17))
"cerealBounds"

#' Anthem and Cigna in national employer auctions
#'
#' Anthem proposed to acquire Cigna, a rival in bidding to provide health
#' benefits to large national employers. When the two insurers finish first
#' and second, common ownership removes the runner-up's constraint on the
#' fee the winner can collect. The example uses win-loss evidence to
#' assess how closely the insurers competed.
#'
#' The first two bidders share a nest. The remaining bidders form a
#' composite alternative. The example uses the paper's exact surplus formula.
#' The common scale cancels from the percentage change in expected profit.
#' It estimates the gain relative to the two separate bidders combined.
#' Flat and nested specifications give about 13 and 46 percent, respectively.
#'
#' A federal court blocked the merger on February 8, 2017. The D.C. Circuit
#' affirmed on April 28, 2017.
#' \href{https://www.justice.gov/atr/case/us-and-plaintiff-states-v-anthem-inc-and-cigna-corp}{DOJ case}.
#'
#' @format A three-row data frame. \code{product} identifies the bidder. \code{shares}
#' are rounded win probabilities. \code{dollarMargin} is the paper's illustrative
#' monthly dollar margin conditional on winning, missing for other bidders.
#' The attributes \code{theta} and \code{winAfterLoss} give the fitted dissimilarity
#' and reported conditional win frequencies. The latter are interpreted as
#' diversions under the paper's runner-up assumption.
#' @source Froeb, Mares, Tschantz and Taragin (2018), The simple algebra of surplus
#' in private values open auctions: A nested logit merger model,
#' Economics Bulletin 38(4), Section 3.3 and footnote 5.
#' \url{https://www.accessecon.com/Pubs/EB/2018/Volume38/EB-18-V38-I4-P209.pdf}
#' @seealso \code{\link{auction2nd.logit.nests}}, \code{\link{procurement}}
#' @examples
#' s <- anthemCigna$shares[1:2] / sum(anthemCigna$shares)
#' total <- sum(s)
#' profitGain <- function(theta) {
#'   before <- -log1p(-total * (1 - (1 - s / total)^theta))
#'   after <- -log1p(-total)
#'   100 * (after / sum(before) - 1)
#' }
#' c(flat = profitGain(1), nested = profitGain(attr(anthemCigna, "theta")))
"anthemCigna"

#' H&R Block and TaxACT in digital tax preparation
#'
#' H&R Block proposed to buy TaxACT in 2010. Both sold software that let US
#' taxpayers prepare their own returns, competing with Intuit's TurboTax. The
#' court blocked the deal in 2011 after considering, among other evidence,
#' how customers switched between providers.
#'
#' The example recovers the HHI increment without
#' requiring the residual firms to be separately identified. Aggregating
#' those firms overstates the level of the HHI. The two sets of predictions
#' are expert estimates, not realized price changes.
#'
#' A federal court blocked the acquisition on October 31, 2011. The court
#' released its public opinion on November 10, 2011.
#' \href{https://www.justice.gov/atr/case/us-v-hr-block-inc-et-al}{DOJ case}.
#'
#' @format A four-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{shares} are fractions of digital do-it-yourself returns including the
#' residual. \code{proportional} and \code{switching} give predicted fractional
#' price changes under share-based and IRS switching diversion, respectively.
#' Unreported changes are missing.
#' @source Majure and Scott Morton (2012), The Year in Review: Economics at
#' the Antitrust Division: 2011, Review of Industrial Organization 41,
#' 321--331. Shares and simulation results from United States v.
#' H&R Block, Inc., 833 F. Supp. 2d 36 (D.D.C. 2011),
#' Memorandum Opinion, background and Warren-Boulton simulation results,
#' pp. 51 and 76--78. \url{https://www.justice.gov/atr/case-document/file/498141/dl}
#' @seealso \code{\link{HHI}}
#' @examples
#' with(taxSoftware, HHI(shares, ownerPost) - HHI(shares, ownerPre))
#' with(subset(taxSoftware, !is.na(switching)),
#'      setNames(100 * (proportional - switching), product))
"taxSoftware"

#' Evanston Northwestern and Highland Park hospitals
#'
#' Evanston Northwestern Healthcare acquired Highland Park Hospital in 2000
#' on Chicago's North Shore. The hospitals negotiated payment rates with
#' health insurers. The retrospective study asks how those rates changed
#' after insurers lost the option to negotiate separately with Highland Park.
#'
#' Shares refer to the hospital system's combined core service area.
#' This is one proposed geography. Downtown teaching hospitals and other
#' hospitals are grouped, affecting index levels. The price estimates are
#' system-level retrospective outcomes. Shares alone cannot recover negotiated
#' hospital prices or insurer bargaining weights.
#'
#' The FTC found the acquisition unlawful on August 2, 2007. Its final order of
#' April 24, 2008 required separate negotiating teams for the hospitals.
#' \href{https://www.ftc.gov/legal-library/browse/cases-proceedings/0110234-evanston-northwestern-healthcare-corporation-enh-medical-group-inc}{FTC case}.
#'
#' @format An eight-row data frame. \code{product} identifies each option. \code{ownerPre} and \code{ownerPost} identify its owners.
#' \code{shares} are the 1999 shares reported by Evanston Northwestern.
#' The \code{priceEffects} attribute contains fractional price effects for all
#' patients relative to Chicago PMSA hospitals under six case-mix adjustments.
#' LOS denotes an additional adjustment for length of stay.
#' @source FTC (2005), Evanston Northwestern Healthcare, Docket 9315, Initial
#' Decision, finding 325. Haas-Wilson and Garmon (2009), Two Hospital Mergers
#' on Chicago's North Shore: A Retrospective Study, FTC Working Paper 294,
#' Table 4, first row.
#' @seealso \code{\link{HHI}}
#' @examples
#' with(evanston, HHI(shares, ownerPost) - HHI(shares, ownerPre))
#' 100 * range(attr(evanston, "priceEffects"))
"evanston"

#' JetBlue and Spirit on two Boston routes
#'
#' JetBlue proposed to acquire Spirit, an ultra-low-cost airline. Both
#' served Boston to Orlando and Boston to Las Vegas. A passenger lost by
#' Spirit could switch to a higher-fare JetBlue ticket.
#'
#' The example assumes diversion proportional to passenger shares with no
#' outside diversion. It recovers the margins consistent with Orlando's
#' gross upward pricing pressure indices (GUPPIs), then transfers those
#' margins to Las Vegas. Residual passengers remain in the denominator.
#' The quarterly airport-pair fares proxy for prices in the trial markets.
#' The fare data can include connecting itineraries. The resulting margins
#' are conditional estimates. GUPPIs measure incentives at baseline prices,
#' not realized fare changes.
#'
#' A federal court blocked the acquisition on January 16, 2024. JetBlue
#' announced abandonment on March 4, 2024.
#' \href{https://www.justice.gov/atr/case/us-and-plaintiff-states-v-jetblue-airways-corporation-and-spirit-airlines-inc}{DOJ case}.
#'
#' @format Four carrier-route rows. \code{route} identifies Boston to
#' Orlando (BOS-MCO) or Las Vegas (BOS-LAS). \code{carrier} names the airline.
#' \code{shares} and \code{guppi} are the plaintiffs' passenger fractions
#' (2021 Q3 through 2022 Q2) and proportional GUPPIs. \code{fare} is the
#' DOT average fare in dollars for \code{quarter}. \code{fareQuarterShare}
#' is the corresponding quarterly passenger fraction.
#' @source US and plaintiff states, JetBlue closing slides, pp. 11-12,
#' \url{https://www.justice.gov/d9/2024-01/419663.pdf}.
#' US DOT, Consumer Airfare Report, Table 1a, carriers B6 and NK,
#' \url{https://data.transportation.gov/d/tfrh-tu9e}.
#' For airline merger simulation methods see Peters (2006), Evaluating
#' the Performance of Merger Simulation, \doi{10.1086/505369}.
#' @seealso \code{\link{upp}}
#' @examples
#' # For each carrier, pressure equals diversion times the rival's
#' # dollar margin divided by the carrier's own fare.
#' pressure <- function(d, margins) {
#'   diversion <- rev(d$shares) / (1 - d$shares)
#'   diversion * rev(margins * d$fare) / d$fare
#' }
#' orlando <- subset(jetBlueSpirit, route == "BOS-MCO")
#' vegas <- subset(jetBlueSpirit, route == "BOS-LAS")
#' stopifnot(identical(orlando$carrier, vegas$carrier))
#' margins <- rev(orlando$guppi / pressure(orlando, c(1, 1)))
#' data.frame(carrier = vegas$carrier, margins,
#'            predicted = pressure(vegas, margins), reported = vegas$guppi)
"jetBlueSpirit"

#' Kroger and Albertsons in three Washington grocery markets
#'
#' Kroger proposed to buy Albertsons and sell stores to C&S. In Washington
#' the two chains competed through local supermarket networks. The example
#' asks how much concentration would remain if the divested stores kept
#' their sales under an independent owner.
#'
#' Rivals outside the transaction retain their shares. Their contributions
#' cancel when computing changes in concentration. Shares rounded to whole
#' percentage points need not reproduce the expert's exact HHI changes.
#' The price effects are approximate readings of a pricing-pressure chart.
#' The remedy table omits Port Townsend, so the remedy fields are missing.
#'
#' On December 10, 2024, a Washington state court permanently blocked the
#' merger and a federal court granted the FTC a preliminary injunction. The FTC
#' dismissed its administrative complaint on December 27, 2024.
#' \href{https://www.ftc.gov/legal-library/browse/cases-proceedings/kroger-companyalbertsons-companies-inc-matter}{FTC case},
#' \href{https://www.atg.wa.gov/antitrust-cases}{Washington Attorney General}.
#'
#' @format One row per \code{market}. \code{albertsons} and \code{kroger}
#' are premerger sales fractions. \code{postHHI} and \code{deltaHHI}
#' are the unremedied level and increase in HHI points. \code{retained}
#' and \code{divested} are the merged firm's and C&S's shares under the
#' remedy. \code{remedyHHI} and \code{remedyDelta} are the corresponding
#' level and increase. \code{albertsonsEffect} and \code{krogerEffect}
#' are proportional predicted price increases without divestitures.
#' @source Nitin Dua (2024), Washington v. Kroger, direct testimony slides
#' 33, 36 and 47, \url{https://appliedantitrust.com/14_merger_litigation/cases_state/kroger_alberstons2024wash_merits/01_king_county/kroger_albertsons_king_cty_demonstratives_dua_direct2024_09_23.pdf}.
#' Fox et al. (2025), Lessons learned from the Kroger-Albertsons merger
#' case, \doi{10.1016/j.jretai.2025.02.005}.
#' @seealso \code{\link{HHI}}
#' @examples
#' d <- krogerAlbertsons
#' # Compute only the changing contributions to HHI.
#' change <- function(a, k, retained, divested) {
#'   before <- HHI(c(a, k))
#'   c(merger = HHI(c(a + k)) - before,
#'     remedy = if (is.na(divested)) NA else HHI(c(retained, divested)) - before)
#' }
#' estimates <- with(d, t(mapply(change, albertsons, kroger, retained, divested)))
#' data.frame(d[c("market", "deltaHHI", "remedyDelta")], estimates)
"krogerAlbertsons"

#' Altria's exit and minority investment in JUUL
#'
#' Altria stopped selling closed-system e-cigarettes and took a 35 percent
#' interest in JUUL Labs (JLI). The FTC challenged the arrangement.
#' The example separates the incentive from owning a stake in a rival
#' from the loss of a product when Altria exits.
#'
#' The six reported shares total 0.959. The HHI check excludes the
#' unreported fringe contribution and uses proportional reallocation.
#' The illustrative Logit model represents the remainder as one product,
#' assumes an outside share of 0.2, unit prices and a price slope of -4.
#' Only Altria values the other firm's profits. The model reports
#' compensating variation per potential buyer in normalized units.
#' Neither the price vector nor the market scale needed to reproduce
#' the expert's annual dollar loss is supplied here.
#'
#' On June 30, 2023, after Altria relinquished its stake, the FTC vacated the
#' administrative law judge's initial decision and dismissed the complaint.
#' \href{https://www.ftc.gov/legal-library/browse/cases-proceedings/191-0075-altria-groupjuul-labs-matter}{FTC case}.
#'
#' @format Six rows with \code{firm}, \code{shares} (unit fractions for
#' cartridges, pods and disposables from October 2017 through September
#' 2018), and \code{afterExit} (projected fractions after proportional
#' reallocation, missing for Altria).
#' @source FTC Docket 9393, Complaint Counsel's Pre-Trial Brief, Figure 1,
#' \url{https://www.ftc.gov/system/files/documents/cases/d09393_cc_pre-trial_briefpublic601467.pdf}.
#' See also Levy et al. (2021), An Analysis of the Altria-Juul Labs Deal,
#' \doi{10.1093/joclec/nhaa033}.
#' @seealso \code{\link{counterfactual}}, \code{\link{CV}}
#' @examples
#' d <- altriaJuul
#' s <- d$shares
#' reallocated <- s[-1] / (1 - s[1])
#' cbind(reallocated, reported = d$afterExit[-1])
#' HHI(reallocated) - HHI(s) # Compare with 652 points in Figure 1
#' firms <- c(d$firm, "Other")
#' inside <- c(s, 1 - sum(s)) * 0.8
#' fit <- specify("logit", "bertrand", prices = rep(1, length(firms)),
#'   ownerPre = firms, labels = firms, priceOutside = 0,
#'   parameters = list(alpha = -4, meanval = log(inside / 0.2) + 4))
#' stake <- diag(length(firms))
#' stake[match("Altria", firms), match("JLI", firms)] <- 0.35
#' minority <- simulate(fit, counterfactual(ownership = stake))
#' withdrawal <- simulate(fit, counterfactual(exit = "Altria"))
#' c(stakeOnly = CV(minority), exitOnly = CV(withdrawal))
"altriaJuul"
