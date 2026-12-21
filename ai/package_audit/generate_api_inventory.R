# Generate the maintained API coverage matrix.  The matrix is intentionally
# explicit: an API is either tied to a formal test or carries a documented
# exclusion explaining why a fixture is not appropriate.

if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
} else {
    library(antitrust)
}

ns <- asNamespace("antitrust")
exports <- sort(getNamespaceExports("antitrust"))
user_exports <- exports[!grepl("^\\.__[CT]__", exports)]
classes <- sort(getClasses(where = ns))
classes <- classes[classes != "ANY"]
generics <- sort(getGenerics(where = ns))

formal_exports <- setdiff(user_exports, c("antitrust_shiny", "plot"))
structural_hook_exports <- c(
    "compound_cost_shocks", "initialize_cost_state",
    "validate_counterfactual", "vertical.barg"
)
export_rows <- data.frame(
    kind = "export", name = user_exports, signature = "",
    status = ifelse(user_exports %in% formal_exports, "formal-test", "documented-exclusion"),
    evidence = ifelse(
        user_exports %in% structural_hook_exports,
        "tests/testthat/test-structural-public-hooks.R",
        ifelse(user_exports %in% formal_exports,
        "tests/testthat/test-model-combinations.R; tests/testthat/test-public-output-methods.R",
        "ai/package_audit/audit_report.md"
        )
    ),
    exclusion_reason = ifelse(
        user_exports == "antitrust_shiny", "Deprecated compatibility warning. The graphical interface lives in competitiontoolbox.",
        ifelse(user_exports == "plot", "Graphics device output is environment-dependent; documented examples remain the smoke check.", "")
    ), stringsAsFactors = FALSE
)

direct_classes <- c(
    "AIDS", "CES", "CESALM", "CESCournot", "CESCournotALM", "CESNests",
    "Cournot", "CournotBLP", "Linear", "LogLin", "Logit", "LogitALM",
    "LogitBLP", "LogitCap", "LogitCapALM", "LogitCournot", "LogitCournotALM",
    "LogitNests", "LogitNestsALM", "PCAIDS", "PCAIDSNests", "Stackelberg",
    "MonComBLP", "MonComCES", "MonComLogit",
    "Auction2ndCap", "Auction2ndCES", "Auction2ndCESALM", "Auction2ndLogit",
    "Auction2ndLogitALM", "Auction2ndLogitNests", "BargainingCES",
    "BargainingCESALM", "BargainingLogit", "BargainingLogitALM",
    "Bargaining2ndCES", "Bargaining2ndLogit"
)
class_rows <- data.frame(
    kind = "S4 class", name = classes, signature = "",
    status = ifelse(classes %in% direct_classes, "formal-test", "documented-exclusion"),
    evidence = ifelse(classes %in% direct_classes,
                      "tests/testthat/test-model-combinations.R; tests/testthat/test-public-output-methods.R",
                      "ai/package_audit/audit_report.md"),
    exclusion_reason = ifelse(classes %in% direct_classes, "",
                              "Abstract/container class or specialized plant-level fixture; inherited behavior is covered by child classes."),
    stringsAsFactors = FALSE
)

tested_generics <- c(
    "CV", "calcBuyerExpectedCost", "calcBuyerValuation", "calcDiagnostics",
    "calcdMC", "calcExpectedLowestCost", "calcExpectedPrice", "calcMC",
    "calcMargins", "calcMarginsAG", "calcOptimalReserve", "calcPriceDelta",
    "calcPrices", "calcPricesAG", "calcProducerSurplus", "calcQuantities",
    "calcRevenues", "calcSellerCostParms", "calcShares", "calcSlopes",
    "calcVC", "cdfG", "cmcr", "diversion", "elast", "getParms", "hhi",
    "getNestsParms", "ownerToMatrix", "ownerToVec", "show", "summary", "upp",
    "validate_counterfactual"
)
method_rows <- do.call(rbind, lapply(generics, function(generic) {
    found <- findMethods(generic, where = ns)
    signatures <- names(found)
    if (!length(signatures)) return(NULL)
    formal <- generic %in% tested_generics
    data.frame(
        kind = "S4 method", name = generic, signature = signatures,
        status = if (formal) "formal-test" else "documented-exclusion",
        evidence = if (formal) {
            if (identical(generic, "validate_counterfactual")) {
                "tests/testthat/test-structural-public-hooks.R"
            } else {
                "tests/testthat/test-public-output-methods.R"
            }
        } else "ai/package_audit/audit_report.md",
        exclusion_reason = if (formal) "" else "Specialized method is not identified by the synthetic core fixture; retain documented example as the review path.",
        stringsAsFactors = FALSE
    )
}))

inventory <- rbind(export_rows, class_rows, method_rows)
inventory <- inventory[order(inventory$kind, inventory$name, inventory$signature), ]
dir.create("ai/package_audit", showWarnings = FALSE, recursive = TRUE)
write.csv(inventory, "ai/package_audit/api_coverage.csv", row.names = FALSE)

cat("exports:", nrow(export_rows), "\n")
cat("classes:", nrow(class_rows), "\n")
cat("generics:", length(generics), "\n")
cat("methods:", nrow(method_rows), "\n")
cat("formal rows:", sum(inventory$status == "formal-test"), "\n")
cat("documented exclusions:", sum(inventory$status == "documented-exclusion"), "\n")

# Render links from the loaded source so inherited methods point to the
# implementing class. Installed packages may lack source references.
if (requireNamespace("pkgload", quietly = TRUE)) {
    source_link <- function(label, fun) {
        file <- getSrcFilename(fun)
        line <- getSrcLocation(fun)
        if (!length(file) || !length(line) || !file.exists(file.path("R", file)))
            stop("Missing source for ", label, ". Run this script from the source root.")
        sprintf("[`%s`](R/%s#L%d)", label, file, line)
    }
    method_link <- function(generic, cls) {
        method <- selectMethod(generic, cls, optional = TRUE,
                               fdef = getGeneric(generic, where = ns))
        if (is.null(method)) return("—")
        source_link(paste0(generic, "(", method@defined[[1L]], ")"), method)
    }
    registry <- get(".model_registry", ns)()
    rows <- vapply(registry, function(entry) {
        cls <- entry$class
        constructor <- if (entry$demand == "blp") ".calibrate_blp_fit" else entry$calibrator
        plants <- cls %in% c("Cournot", "Stackelberg")
        demand <- if (plants) "calcPrices" else "calcShares"
        conduct <- if (cls == "Auction2ndCap") "calcOptimalReserve" else "calcMargins"
        equilibrium <- if (plants) "calcQuantities" else if (extends(cls, "AIDS"))
            "calcPriceDelta" else "calcPrices"
        columns <- c(paste0("`", entry$id, "`"), cls,
            source_link(constructor, get(constructor, ns, inherits = FALSE)),
            method_link(demand, cls), method_link(conduct, cls),
            method_link(equilibrium, cls), method_link("CV", cls),
            method_link("calcProducerSurplus", cls))
        paste0("| ", paste(columns, collapse = " | "), " |")
    }, character(1))
    single_solve <- names(Filter(function(x) isTRUE(x$baseline_only), registry))
    writeLines(c(
        "# Model implementation map", "",
        "Regenerate from the repository root with `Rscript ai/package_audit/generate_api_inventory.R`.",
        "Each row comes from the registry. Method links name the class selected by S4 dispatch.",
        "A dash means no matching method. The equilibrium column shows the default path.", "",
        paste("Calibration solves only the baseline for",
              paste(sprintf("`%s`", single_solve), collapse = ", "),
              "through", paste0(source_link(".fit_bertrand_prices", get(".fit_bertrand_prices", ns)), ".")),
        "", paste("For stored equilibrium checks, see", source_link("checkEquilibrium", get("checkEquilibrium", ns)),
              "and", source_link(".eq_family", get(".eq_family", ns)), "for model coverage."), "",
        "| Model | Result class | Calibration | Demand | Conduct | Equilibrium | Consumer welfare | Producer welfare |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |", rows
    ), "MODEL_MAP.md")
}
