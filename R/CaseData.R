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
