# From the package root, run Rscript --vanilla data-raw/merger-evidence.R.
# Full source references and model assumptions are in R/MergerEvidence.R.

# Romeo (2012), EAG 12-1, Table 5. Keep all displayed brands, including
# nonmerging firms. Numbers in the paper are percentages. The price change
# column is for comparison only. No post-merger data enter calibration.
inBev <- data.frame(
  brand = c("Busch", "Busch Light", "Bud Select", "Budweiser", "Bud Light",
            "Michelob", "Michelob Light", "Michelob Ultra", "Natural",
            "Natural Light", "Labatt's", "Labatt's Light",
            "Coors", "Coors Light", "Keystone", "Keystone Light",
            "Miller Genuine Draft", "Miller High Life", "Miller Lite",
            "Milwaukee's Best", "Milwaukee's Best Light", "Corona", "Heineken"),
  ownerPre = rep(c("Anheuser-Busch", "InBev", "Coors", "Miller",
                   "Grupo Modelo", "Heineken"), c(10, 2, 4, 5, 1, 1)),
  shares = c(1.84, 1.21, .16, 2.67, 3.29, .14, .46, 1.27, .63, .25,
             3.09, 2.99, .26, 4.03, .43, 1.44, .17, .67, .98, 1.25,
             .34, 1.21, .79) / 100,
  margins = c(47.66, 46.22, 45.70, 44.49, 41.10, 51.46, 40.11, 38.53, 48.19,
              45.35, 41.76, 36.27, 37.78, 41.01, 40.71, 45.26, 41.76, 45.31,
              40.25, 42.85, 37.74, 37.01, 36.77) / 100,
  paperChange = c(1.74, 1.44, 1.00, 1.36, 1.24, 1.02, .73, .37, .37, .48,
                  3.48, 3.46, -.12, .23, -.05, .56, -.17, -.02, .01, -.03,
                  -.14, -.09, -.04) / 100,
  stringsAsFactors = FALSE
)
inBev$ownerPost <- inBev$ownerPre
inBev$ownerPost[inBev$ownerPre == "Anheuser-Busch"] <- "InBev"
# With the Logit price coefficient set to -1, the firm's common absolute
# markup is 1/(1 - firm share). This identifies relative price indices.
firmShare <- with(inBev, ave(shares, ownerPre, FUN = sum))
inBev$prices <- 1 / (inBev$margins * (1 - firmShare))

# DeGraba, The Antitrust Revolution, 5th ed., Table 3-1. Exclude idle Coal Creek.
archCoal <- data.frame(
  mine = c("Black Thunder", "North Rochelle", "Buckskin", "N.A.R.C.",
           "Caballo", "Rawhide", "Antelope", "Jacobs Ranch", "Cordero Rojo",
           "Belle Ayr", "Eagle Butte"),
  ownerPre = rep(c("Arch", "Triton", "Peabody", "Kennecott", "R.A.G."),
                 c(1, 2, 3, 3, 2)),
  quantities = c(62.6, 23.9, 17.5, 80.1, 22.7, 3.6, 29.5, 35.5, 36.1, 17.8, 24.7),
  capacity = c(68, 35, 24, 83, 30, 10, 30, 40, 48, 23, 30),
  stringsAsFactors = FALSE
)
archCoal$ownerPost <- archCoal$ownerPre
archCoal$ownerPost[archCoal$mine == "North Rochelle"] <- "Arch"
archCoal$ownerPost[archCoal$mine == "Buckskin"] <- "Kiewit"
# Gerking et al. (2000), section 7.3, existing buyers and market area.
attr(archCoal, "elasticities") <- c(existingBuyers = -.33, includingEntry = -2.23)

save(inBev, file = "data/inBev.rda", version = 2)
save(archCoal, file = "data/archCoal.rda", version = 2)
