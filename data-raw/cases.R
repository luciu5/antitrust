# Weinberg and Hosken (2008), Table 1, Table 2, Appendix A tables 1 and 7.
oil=list(names=c("Castrol","Havoline","Mobil","Pennzoil","Private","Quaker","Valvoline"),
 p=c(1.23,1.11,.95,1.2,.85,1.24,1.19),s=c(.18,.09,.1,.32,.08,.09,.14),
 m=c(4,6),pl=5,dd=c(8.05,-4.32,7.48,3.71,NA,7.65,5.60),beforeafter=c(6.77,-6.43,5.45,1.95,-2.14,5.63,3.78),
 E=matrix(c(-3.17,.55,.90,.45,.14,.55,.72,
 .53,-4.65,.65,.46,-.45,.63,.53,
 .42,.33,-7.09,.41,-.78,.26,.24,
 .45,.21,.29,-1.81,-.04,.13,.17,
 .20,.22,.41,.17,-1,.03,.12,
 1.15,-.19,.89,.24,.27,-3.44,.22,
 .51,.73,.37,.54,.42,.10,-3.07),7,byrow=TRUE))
syrup=list(names=c("AuntJemima","HungryJack","LogCabin","MrsButterworth","Private"),
 p=c(1.94,1.76,1.82,1.93,1.1),s=c(.20,.07,.22,.19,.32),m=3:4,pl=5,
 dd=c(-.35,-.28,1.4,-2.08,NA),beforeafter=c(.8,1.25,2.74,-.74,1.11),
 E=matrix(c(-1.86,-.01,.32,.32,-.08,
 .27,-2.62,-.29,.68,.29,
 .21,.11,-1.93,.43,.15,
 .42,.30,.47,-2.35,.34,
 .17,.18,.34,.26,-1.53),5,byrow=TRUE))
mobile=list(names=c("Verizon","ATT","TMobile","Sprint"),p=c(37.52,36.58,33.8,32.03),
 s=c(35,32.4,17.1,14.3),marks=c(22.71,18.3,11.8,13),eta=.3,m=3:4)
distance=list(names=c("ATT","MCI","Sprint","Other1","Other2","Other3"),p=c(.17,rep(.16,5)),
 s=c(207.06,52.13,33.09,rep(14.90,3)),marks=c(.44*.17,.25*.16,rep(NA,4)),eta=.7,m=1:2)

# Inputs from the tables identified on the corresponding data pages.
market <- function(d) {
  post <- d$names
  post[d$m] <- post[d$m[1]]
  data.frame(product = d$names, ownerPre = d$names, ownerPost = post,
             prices = d$p, shares = d$s / sum(d$s), stringsAsFactors = FALSE)
}
retail <- function(d) {
  x <- market(d)
  x$ownElasticity <- diag(d$E)
  x$effect <- d$dd / 100
  attr(x, "elasticities") <- structure(d$E, dimnames = list(d$names, d$names))
  x
}
motorOil <- retail(oil)
pancakeSyrup <- retail(syrup)
# Aurora owned Mrs. Butterworth before buying Log Cabin.
pancakeSyrup$ownerPost[syrup$m] <- "MrsButterworth"
mobileWireless <- transform(market(mobile), connections = mobile$s / 100,
                            margins = mobile$marks / mobile$p)
longDistance <- transform(market(distance), quantities = distance$s,
                          margins = distance$marks / distance$p)
# Gray, Nolan and Slade (2024), Section 3.3 and Tables 7--8.
canola <- data.frame(
  scenario = rep(c("2023", "planned2025"), each = 6),
  product = rep(c("Bunge", "Viterra", "Richardson", "Cargill", "Dreyfus", "ADM"), 2),
  quantities = c(2.441, .788, 2.610, 3.218, .765, 1.544,
                 2.441, 3.038, 2.610, 3.218, 1.800, 1.544),
  stringsAsFactors = FALSE)
canola$prices <- 80
canola$demandIntercept <- 300
canola$ownerPre <- canola$product
canola$ownerPost <- ifelse(canola$product == "Viterra", "Bunge", canola$product)
refinedSugar <- data.frame(
  product = c("United", "Imperial", "ASR", "LSR", "CSC", "NSM", "Michigan",
              "Western", "Zucarmex", "Sucro Sourcing", "L&S", "Imports"),
  narrow = c(34,20,25,7,3,2,0,0,0,0,0,7)/100,
  broad = c(29,17,28,7,6,3,1,1,0,0,0,7)/100, stringsAsFactors = FALSE)
refinedSugar$ownerPre <- refinedSugar$product
refinedSugar$ownerPost <- ifelse(refinedSugar$product == "Imperial", "United",
                                 refinedSugar$product)
cerealBounds <- data.frame(postHHI = 5000, deltaHHI = 2000)
for (nm in c("motorOil", "pancakeSyrup", "mobileWireless", "longDistance",
             "canola", "refinedSugar", "cerealBounds")) {
  save(list = nm, file = file.path("data", paste0(nm, ".rda")), version = 2)
}

anthemCigna <- data.frame(product = c("Anthem", "Cigna", "Others"),
  shares = c(.389984, .109928, .500087), dollarMargin = c(24.50, NA, NA),
  stringsAsFactors = FALSE)
attr(anthemCigna, "theta") <- .692285
attr(anthemCigna, "winAfterLoss") <- c(CignaAfterAnthem = .18, AnthemAfterCigna = .61)
taxSoftware <- data.frame(product = c("TurboTax", "HRBlock", "TaxACT", "Other"),
  shares = c(.622, .156, .128, .094), proportional = c(NA, .025, .122, NA),
  switching = c(NA, .022, .105, NA), stringsAsFactors = FALSE)
taxSoftware$ownerPre <- taxSoftware$product
taxSoftware$ownerPost <- c("TurboTax", "HRBlock", "HRBlock", "Other")
evanston <- data.frame(product = c("Evanston", "Highland Park", "Lake Forest",
  "Advocate Lutheran General", "Rush North Shore", "St. Francis",
  "Downtown teaching", "Other"), shares = c(.44,.11,.03,.07,.14,.07,.07,.07),
  stringsAsFactors = FALSE)
evanston$ownerPre <- evanston$product
evanston$ownerPost <- c("Evanston", "Evanston", evanston$product[3:8])
attr(evanston, "priceEffects") <- c(APDRGSOI = .155, APDRGSOI_LOS = .166,
  DRG = .150, DRG_LOS = .165, Weights = .142, Weights_LOS = .168)
for (nm in c("anthemCigna", "taxSoftware", "evanston")) {
  save(list = nm, file = file.path("data", paste0(nm, ".rda")), version = 2)
}
