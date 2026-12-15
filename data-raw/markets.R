# Run from the package root. Sources refer to antitrust commit e6ca9d5.
# Preserve both published example share vectors, which were rounded separately.
# R/LogitFunctions.R and R/CESFunctions.R
beer <- data.frame(
  product = c("BUD", "OLD STYLE", "MILLER", "MILLER-LITE", "OTHER-LITE", "OTHER-REG"),
  ownerPre = c("BUD", "OLD STYLE", "MILLER", "MILLER", "OTHER-LITE", "OTHER-REG"),
  prices = c(.0441, .0328, .0409, .0396, .0387, .0497),
  shares = c(.066, .172, .253, .187, .099, .223),
  revenueShares = c(.071, .137, .251, .179, .093, .269),
  margins = c(.3830, .5515, .5421, .5557, .4453, .3769)
)
beer$ownerPost <- replace(beer$ownerPre, 2, "BUD")

# R/Auction2ndLogitFunctions.R, in dollars throughout
procurement <- data.frame(
  product = paste("Bidder", 1:4), ownerPre = 1:4, ownerPost = c(1L, 2L, 2L, 4L),
  prices = c(35.53, 154, 84.08, 53.16) * 1000,
  costs = c(NA, 101, NA, NA) * 1000,
  shares = c(.29, .40, .28, .03)
)

# man/Sim-Functions.Rd, Philadelphia National Bank example
prices <- c(
  2.46, 2.21, 2.4, 2.29, 2.05, 2.45, 1.13, 2.39, 2.66, 2.73,
  1.83, 1.84, 2.76, 2.46, 1.1, 2.53, 2.27, 2.31, 2.72, 1.96, 2.26,
  2.63, 2.07, 2.31, 1.33, 2.67, 2.68, 2.59, 2.62, 1.85, 2.63, 1.51,
  1.8, 2.66, 1.4, 2.39, 2.35, 1.82
)

shares <- c(
  0.12499, 0.11462, 0.07748, 0.05231, 0.05168, 0.02918, 0.01622,
  0.01245, 0.00992, 0.00578, 0.00461, 0.00417, 0.00415, 0.00275,
  0.00271, 0.00214, 0.00206, 0.00184, 0.00176, 0.00155, 0.00151,
  0.00146, 0.00146, 0.00103, 0.00101, 0.00095, 8e-04, 0.00066,
  0.00062, 0.00061, 0.00057, 0.00053, 0.00053, 5e-04, 0.00049,
  0.00048, 0.00041, 0.00039
)

pnb <- data.frame(
  product = paste("Bank", seq_along(prices)), ownerPre = seq_along(prices),
  ownerPost = replace(seq_along(prices), 3, 2L), prices = prices, shares = shares
)

save(beer, file = "data/beer.rda", version = 2)
save(procurement, file = "data/procurement.rda", version = 2)
save(pnb, file = "data/pnb.rda", version = 2)
