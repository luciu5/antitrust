# Run in a fresh R session for each revision. Example from the repo root
# Rscript --vanilla benchmarks/calibration.R . /tmp/before.rds
# Rscript --vanilla benchmarks/calibration.R . /tmp/after.rds /tmp/before.rds
# Set ANTITRUST_SIZES=4,10,38,100,250 for larger markets.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
if (length(args) == 3L) {
    stopifnot(normalizePath(args[2], mustWork = FALSE) != normalizePath(args[3], mustWork = TRUE))
    reference <- readRDS(args[3])
}
pkgload::load_all(args[1], quiet = TRUE)
set.seed(1949)
sizes <- as.integer(strsplit(Sys.getenv("ANTITRUST_SIZES", "4,10,38"), ",")[[1]])
stopifnot(all(sizes >= 4))

# Count price solver entries separately so the instrumentation is untimed.
count_solves <- function(fit_market, merge_market) {
    prices <- antitrust::calcPrices
    calls <- 0L
    testthat::local_mocked_bindings(
        calcPrices = function(...) {
            calls <<- calls + 1L
            prices(...)
        }, .package = "antitrust")
    fit <- fit_market()
    baseline <- calls
    merge_market(fit)
    c(calibration = baseline, merger = calls - baseline)
}

median_ms <- function(f) {
    f()
    median(replicate(7L, 1000 * system.time(f(), gcFirst = FALSE)[["elapsed"]]))
}

# Total bytes reported by R's allocator in one warmed call, excluding
# new-page markers. Profiling is separate from the timing samples.
allocated_bytes <- function(f) {
    if (!capabilities("profmem")) return(NA_real_)
    log <- tempfile()
    on.exit(unlink(log))
    utils::Rprofmem(log)
    tryCatch(f(), finally = utils::Rprofmem(NULL))
    lines <- readLines(log)
    sum(as.numeric(sub(" .*", "", grep("^[0-9]+ ", lines, value = TRUE))))
}

market <- function(demand, n) {
    p <- seq(2, 3, length.out = n)
    s <- .8 * p / sum(p)
    m <- if (demand == "logit") 1 / (1.5 * p * (1 - s)) else 1 / (4 - 3 * s)
    owner <- seq_len(n)
    post <- replace(owner, 2L, 1L)
    fit_market <- function() calibrate(demand, "bertrand", prices = p, shares = s,
        margins = m, ownerPre = owner, insideSize = 100)
    merge_market <- function(fit) simulate(fit, ownerPost = post)
    fit <- fit_market()
    result <- merge_market(fit)
    checks <- checkEquilibrium(result)
    foc <- checks[checks$check == "stationarity", ]
    stopifnot(all(checks$status[checks$check != "curvature"] == "pass"),
              sum(foc$stage == "pre") == n, sum(foc$stage == "post") == n)
    values <- list(parameters = coef(fit), mc = calcMC(fit), pre = result@pricePre,
        residuals = foc$value,
        post = result@pricePost, quantities = calcQuantities(result, FALSE),
        shares = calcShares(result, FALSE), margins = calcMargins(result, FALSE),
        elasticities = elast(result, FALSE), diversion = diversion(result, FALSE),
        profits = calcProducerSurplus(result, FALSE), cv = CV(result))
    solves <- count_solves(fit_market, merge_market)
    timing <- data.frame(demand, n, calibration_solves = solves[[1]],
        merger_solves = solves[[2]], calibration_ms = median_ms(fit_market),
        merger_ms = median_ms(function() merge_market(fit)),
        calibration_bytes = allocated_bytes(fit_market),
        merger_bytes = allocated_bytes(function() merge_market(fit)))
    print(timing, row.names = FALSE)
    list(values = values, timing = timing)
}

cases <- expand.grid(demand = c("logit", "ces"), n = sizes, stringsAsFactors = FALSE)
results <- Map(market, cases$demand, cases$n)
if (length(args) == 3L) {
    stopifnot(isTRUE(all.equal(lapply(results, "[[", "values"),
                             lapply(reference, "[[", "values"), tolerance = 1e-10)))
}
saveRDS(results, args[2])
