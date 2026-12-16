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

save(beer, file = "data/beer.rda", version = 2)
save(procurement, file = "data/procurement.rda", version = 2)
# Rebuild the separate Philadelphia application with data-raw/pnb.R.
