# Run from the package root. DOJ closing slide 11 reports passenger shares
# (2021 Q3 through 2022 Q2). Slide 12 reports GUPPIs.
# USDOT Table 1a (tfrh-tu9e): for the fares and quarterly shares use records
# 202221072113204BOSMCO and 202211072112889BOSLAS. In these records
# B6 is carrier_lg and NK is carrier_low.
jetBlueSpirit <- data.frame(
  route = rep(c("BOS-MCO", "BOS-LAS"), each = 2),
  carrier = rep(c("JetBlue", "Spirit"), 2),
  shares = c(.42, .15, .41, .14),
  guppi = c(.031, .263, .024, .286),
  quarter = rep(c("2022Q2", "2022Q1"), each = 2),
  fare = c(262.8549221, 151.4611686, 295.1001649, 122.629148),
  fareQuarterShare = c(.4094483314, .1525911708, .3810870248, .1401193842)
)
save(jetBlueSpirit, file = "data/jetBlueSpirit.rda", version = 2)

# Nitin Dua, Washington direct demonstratives, slides 33, 36 and 47.
# Chart readings are approximate. Port Townsend is absent from slide 36.
krogerAlbertsons <- data.frame(
  market = c("Seattle NE", "Tacoma W", "Port Townsend"),
  albertsons = c(.44, .44, .66), kroger = c(.54, .36, .34),
  postHHI = c(9585, 6866, 10000), deltaHHI = c(4738, 3211, 4491),
  retained = c(.72, .54, NA), divested = c(.26, .26, NA),
  remedyHHI = c(5881, 4015, NA), remedyDelta = c(1033, 360, NA),
  albertsonsEffect = c(.064, .044, .100), krogerEffect = c(.110, .065, .131)
)
save(krogerAlbertsons, file = "data/krogerAlbertsons.rda", version = 2)

# FTC Docket 9393, Complaint Counsel pre-trial brief, Figure 1.
altriaJuul <- data.frame(
  firm = c("Altria", "ITG", "JTI", "JLI", "NJOY", "Reynolds"),
  shares = c(.101, .066, .037, .510, .018, .227),
  afterExit = c(NA, .073, .041, .567, .020, .253)
)
save(altriaJuul, file = "data/altriaJuul.rda", version = 2)
