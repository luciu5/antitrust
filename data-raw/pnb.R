# From the antitrust root run Rscript data-raw/pnb.R /path/to/mergerBayes
# mergerBayes ca3820039e63121473316b6f3a4e53a4d5263657, Git blob
# 4ff39333b58a1b6ca3bab2982683934cd939c841. Revisit the checks for a new release.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1L]] else "../mergerBayes"
path <- file.path(root, "data/analysis/supreme_data_operating_v3.RData")
stopifnot(file.exists(path), unname(tools::md5sum(path)) == "1bf51713b85fc3487a022d74aa1ba453")
paper <- new.env()
load(path, envir = paper)
x <- subset(paper$simdata, event_id == 1 & as.character(year) == "1960")
x <- x[order(-x$total_deposits, as.character(x$tophold)), ]
stopifnot(nrow(x) == 39L, !anyNA(x$tophold), !anyDuplicated(x$tophold),
          all(x$data_construction_version == "banking_operating_v3"),
          all(x$price_source == "sim_price_annual"), all(x$margin_observed),
          all(x$margin_source == "manual_operating_v3_total_expenses_once"),
          all(x$rate_deposits == x$rate_deposits_annual),
          max(abs(x$rate_deposits * x$selected_input_markdown_ratio -
                  x$selected_margin_level)) < 1e-12)
acquirer <- "298816"
target <- "889018"
ids <- as.character(x$tophold)
stopifnot(all(c(acquirer, target, "312217") %in% ids))
pnb <- data.frame(bank = as.character(x$bank_name), ownerPre = ids,
                  ownerPost = replace(ids, ids == target, acquirer),
                  prices = x$rate_deposits, quantities = x$total_deposits,
                  margins = x$selected_input_markdown_ratio,
                  stringsAsFactors = FALSE)
attr(pnb, "acquirer") <- acquirer
attr(pnb, "target") <- target
attr(pnb, "insideSize") <- sum(pnb$quantities) * 1e6
save(pnb, file = "data/pnb.rda", version = 2, compress = "xz")
