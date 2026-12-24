## Class-aware state-transition primitives for sequential counterfactuals.
##
## The legacy S4 economic model is the only state a Counterfactual path
## carries between steps.  `.promote_post_to_pre()` turns a solved
## post-counterfactual legacy result into the "pre" state for the next
## step (the Markov transition); `.expand_entrant()` grows a model's
## product dimension for a new single-product entrant; `.apply_quality()`
## applies a proportional attractiveness shock under each demand family's
## normalization convention.
## These never call calibrate() and never touch structural parameters
## (alpha/gamma/nests/...), except for an explicitly requested quality shock
## or a cost-reference rebase of the plain second-score Logit score index.

setGeneric(".promote_post_to_pre", function(model, step) {
    standardGeneric(".promote_post_to_pre")
})

## Default: every "*Pre"/"*Post" slot pair on the object is promoted by
## copying the Post value into Pre.  Structural cost state is stored as an
## ordinary attribute by the architecture layer and therefore travels with
## the copied S4 value; `mcDelta` remains the current cumulative shock supplied
## by the simulation loop.  `subset` (the exit mask) is intentionally left as
## is by this default method; sequential exit persistence is handled explicitly
## by the simulate() loop so later steps can extend the mask when products are
## exited or entered.
setMethod(".promote_post_to_pre", "ANY", function(model, step) {
    if (identical(class(model)[[1L]], "Auction2ndLogit")) {
        if (is.na(model@normIndex) &&
            !isTRUE(all.equal(as.numeric(model@priceOutside), 0))) {
            stop("Sequential plain Logit auctions require a zero outside cost shock; nonzero outside cost shocks have no implemented revenue-state promotion.")
        }
        ## eta = value + alpha * effective cost is relative to this step's
        ## pre-cost state. Carry the solved winning index before promoting
        ## costs; otherwise the next pre-state silently restores old shares.
        delta <- .auction_effective_cost_delta(model)
        outside_delta <- if (is.na(model@normIndex)) model@priceOutside else
            delta[model@normIndex]
        model@slopes$meanval <- model@slopes$meanval +
            model@slopes$alpha * (delta - outside_delta)
    }
    # A promoted CES equilibrium has no observed expenditure targets.
    if (methods::is(model, "CES")) attr(model, "antitrust_missing_shares") <- TRUE
    attr(model, "equilibrium_baseline") <- NULL
    # The old quality baseline belongs only to the step that changed it.
    attr(model, "antitrust_meanval_pre") <- NULL
    slots <- methods::slotNames(model)
    if ("subset" %in% slots) {
        attr(model, "antitrust_subset_pre") <- model@subset
    }
    if (methods::is(model, "Antitrust")) {
        attr(model, "antitrust_owner_pre") <- .model_owner_ids(model, preMerger = FALSE)
    }
    post_slots <- grep("Post$", slots, value = TRUE)
    for (post_slot in post_slots) {
        pre_slot <- sub("Post$", "Pre", post_slot)
        if (pre_slot %in% slots) {
            methods::slot(model, pre_slot) <- methods::slot(model, post_slot)
        }
    }
    cost_state <- .cost_state(model)
    if (!is.null(cost_state)) {
        cost_state$preCumulative <- model@mcDelta
        model <- .set_cost_state(model, cost_state)
    }
    if (!is.null(attr(model, "antitrust_revenue_retention", exact = TRUE))) {
        model <- setRetention(model, retentionPre = getRetention(model, FALSE))
    }
    model
})

## Entry and quality are implemented for the following concrete descendants.
## The generic Logit/CES methods handle the demand state, while the entrant
## expansion below carries each descendant's additional product primitive.
## BLP remains excluded from entry because its state is not a flat product
## vector and its simulation methods have separate contracts.
.entry_supported_classes <- c(
    "Logit", "LogitCournot", "CES", "CESCournot",
    "MonComLogit", "MonComCES", "LogitNests", "CESNests",
    "LogitCap", "Auction2ndLogit", "BargainingLogit",
    "Bargaining2ndLogit", "Auction2ndCES", "BargainingCES",
    "LogitALM", "LogitCournotALM", "CESALM", "CESCournotALM",
    "LogitNestsALM", "LogitCapALM", "Auction2ndLogitALM",
    "Auction2ndCESALM", "BargainingLogitALM", "BargainingCESALM",
    "Bargaining2ndCES"
)

## Quality is additionally supported for LogitBLP via its own
## sigmaNest-scaled method below (LogitBLP's product dimension is a flat
## vector for this purpose, unlike entry's ownership/cost-state expansion).
.quality_supported_classes <- c(.entry_supported_classes, "LogitBLP")

.require_supported_transition <- function(model, supported, action) {
    if (!(class(model)[[1L]] %in% supported)) {
        stop("'", action, "' is only supported for models of exact class ",
             paste(supported, collapse = ", "),
             "; this fit is class '", class(model)[[1L]], "'")
    }
    invisible(model)
}

.require_entry_supported <- function(model, action = "entry") {
    .require_supported_transition(model, .entry_supported_classes, action)
}

.require_quality_supported <- function(model, action = "quality") {
    .require_supported_transition(model, .quality_supported_classes, action)
}

## Expand a Logit/CES-family model's product dimension for one new
## single-product entrant.  Reuses the existing exported `ownerToMatrix()`
## generic for ownership expansion rather than inventing new ownership
## math; all other product-dimensional slots are appended positionally at
## the end, so pre-existing product indices/labels are never disturbed.
setGeneric(".expand_entrant", function(model, entrant) {
    standardGeneric(".expand_entrant")
})

## A calibrated Bertrand result keeps its inferred constant marginal-cost
## level in the internal cost state.  This avoids re-identifying incumbent
## costs after ownership or demand-state changes.  A direct legacy object
## without that state still follows its historical calcMC() implementation.
## Entry appends the supplied entrant cost to the same state; the entry cost is
## therefore independent of incumbent margins and ownership.
setMethod(".expand_entrant", "Logit", function(model, entrant) {
    .require_entry_supported(model, "entry")
    if (entrant@label %in% model@labels) {
        stop("entrant label '", entrant@label, "' duplicates an existing product label")
    }

    owner_pre <- ownerToMatrix(model, preMerger = TRUE)
    owner_post <- ownerToMatrix(model, preMerger = FALSE)
    pre_ids <- .model_owner_ids(model)
    post_ids <- .model_owner_ids(model, preMerger = FALSE)
    if (!is.null(pre_ids) || !is.null(post_ids)) {
        used <- unique(c(pre_ids, post_ids))
        firm <- make.unique(c(used, entrant@label))[length(used) + 1L]
        if (!is.null(pre_ids)) attr(model, "antitrust_owner_pre") <- c(pre_ids, firm)
        if (!is.null(post_ids)) attr(model, "antitrust_owner_post") <- c(post_ids, firm)
    }
    n <- nrow(owner_pre)
    expand_owner <- function(owner) {
        expanded <- matrix(0, nrow = n + 1L, ncol = n + 1L)
        expanded[seq_len(n), seq_len(n)] <- owner
        expanded[n + 1L, n + 1L] <- 1
        expanded
    }
    model@ownerPre <- expand_owner(owner_pre)
    model@ownerPost <- expand_owner(owner_post)

    model@labels <- c(model@labels, entrant@label)
    retention <- attr(model, "antitrust_revenue_retention", exact = TRUE)
    if (!is.null(retention)) {
        retention$pre <- c(retention$pre, 1)
        retention$post <- c(retention$post, 1)
        attr(model, "antitrust_revenue_retention") <- retention
    }
    pre_subset <- attr(model, "antitrust_subset_pre", exact = TRUE)
    if (is.null(pre_subset)) pre_subset <- model@subset
    price_start <- entrant@priceStart
    if (!length(price_start)) {
        active_prices <- model@pricePre[pre_subset & is.finite(model@pricePre)]
        price_start <- mean(active_prices)
        if (model@output || !class(model)[1L] %in% .combination_classes) {
            cost_start <- 1.25 * entrant@cost
            if (!is.finite(cost_start)) cost_start <- entrant@cost
            price_start <- max(cost_start, price_start, sqrt(.Machine$double.eps), na.rm = TRUE)
        }
    }
    model@pricePre <- c(model@pricePre, price_start)
    model@pricePost <- c(model@pricePost, price_start)
    ## Entry supplies a new product's marginal-cost primitive directly.  Keep
    ## it in the persistent cost state so incumbents remain tied to their
    ## calibrated costs even though the entrant has no observed margin.
    cost_state <- .cost_state(model)
    if (!is.null(cost_state) && !is.null(cost_state$base)) {
        cost_state$base <- c(cost_state$base, entrant@cost)
        cost_state$baseRetention <- c(cost_state$baseRetention, 1)
        cost_state$preCumulative <- c(cost_state$preCumulative, 0)
        names(cost_state$base) <- model@labels
        model <- .set_cost_state(model, cost_state)
        model@mcPre <- c(model@mcPre, entrant@cost)
        model@mcPost <- c(model@mcPost, entrant@cost)
    } else {
        model@mcPre <- c(model@mcPre, NA_real_)
        model@mcPost <- c(model@mcPost, NA_real_)
    }
    model@mcDelta <- c(model@mcDelta, 0)
    model@subset <- c(model@subset, TRUE)
    attr(model, "antitrust_subset_pre") <- c(pre_subset, FALSE)
    model@priceStart <- c(model@priceStart, price_start)
    # An entrant's trial price is not an observation of the incumbent
    # price level. Keep level-free auctions in their additive cost units.
    unpriced <- methods::is(model, "Auction2ndLogit") && all(is.na(model@prices))
    model@prices <- c(model@prices, if (unpriced) NA_real_ else price_start)
    model@margins <- c(model@margins, NA_real_)
    if (length(model@weights)) model@weights <- c(model@weights, 1)
    model@slopes$meanval <- c(model@slopes$meanval, entrant@meanval)
    names(model@slopes$meanval) <- model@labels

    ## Nested demand carries product-to-nest membership and a nest-level
    ## curvature vector.  A nested entrant must state its nest explicitly;
    ## a new singleton has the family-specific limiting curvature.
    if (methods::is(model, "LogitNests") || methods::is(model, "CESNests")) {
        nest <- entrant@extras$nest
        if (is.null(nest) || length(nest) != 1L || is.na(nest) ||
            !nzchar(as.character(nest))) {
            stop("entry into nested models requires entrant extra 'nest'")
        }
        nest <- as.character(nest)
        old_nests <- as.character(model@nests)
        model@nests <- factor(c(old_nests, nest),
                              levels = unique(c(levels(model@nests), nest)))
        sigma <- model@slopes$sigma
        if (is.null(sigma)) sigma <- numeric()
        if (!(nest %in% names(sigma))) {
            singleton_sigma <- if (methods::is(model, "CESNests")) 0 else 1
            sigma <- c(sigma, stats::setNames(singleton_sigma, nest))
        }
        model@slopes$sigma <- sigma
        if (!model@constraint) {
            free <- tabulate(model@nests, nbins = length(sigma)) > 1L
            # ALM starts also carry the outside share before the nest scales.
            prefix <- if (methods::is(model, "LogitNestsALM")) 1:2 else 1L
            model@parmsStart <- c(model@parmsStart[prefix], sigma[free])
        }
    }

    ## Capacity-constrained Logit needs a capacity primitive for the new
    ## product.  Do not infer it from a synthetic margin or price.
    if (methods::is(model, "LogitCap")) {
        capacity <- entrant@extras$capacity
        if (is.null(capacity) || length(capacity) != 1L ||
            !is.numeric(capacity) || is.na(capacity) || capacity < 0 ||
            (is.infinite(capacity) && capacity < 0)) {
            stop("entry into LogitCap requires entrant extra 'capacity'")
        }
        model@capacitiesPre <- c(model@capacitiesPre, as.numeric(capacity))
        model@capacitiesPost <- c(model@capacitiesPost, as.numeric(capacity))
    }

    ## Bargaining classes require a product-level bargaining-power primitive;
    ## the historical entry default is 0.5 and an entrant may override it.
    ## The concrete Logit/CES bargaining classes contain their own bargaining
    ## slots rather than inheriting the virtual `Bargaining` container.
    if (all(c("bargpowerPre", "bargpowerPost") %in% methods::slotNames(model))) {
        bargpower <- entrant@extras$bargpower
        if (is.null(bargpower)) {
            if (any(model@bargpowerPre != .5, na.rm = TRUE)) {
                warning("Entrant '", entrant@label,
                        "' defaults to bargpower = 0.5, which differs from incumbent power. Set 'bargpower' in entrant() to confirm or change it.",
                        call. = FALSE)
            }
            bargpower <- .5
        }
        if (length(bargpower) != 1L || !is.numeric(bargpower) ||
            !is.finite(bargpower) || bargpower < 0 || bargpower > 1) {
            stop("entrant extra 'bargpower' must be a finite number in [0, 1]")
        }
        model@bargpowerPre <- c(model@bargpowerPre, as.numeric(bargpower))
        model@bargpowerPost <- c(model@bargpowerPost, as.numeric(bargpower))
    }

    # Preserve the observed spending targets, including through multiple
    # simultaneous entries. The expanded S4 slots require positive shares.
    ces <- methods::is(model, "CES")
    if (ces) {
        observed <- attr(model, "antitrust_observed_shares", exact = TRUE)
        if (is.null(observed)) observed <- model@shares
        attr(model, "antitrust_observed_shares") <- c(observed, NA_real_)
    }
    expanded <- model
    attr(expanded, "antitrust_subset_pre") <- model@subset
    entrant_shares <- calcShares(expanded, preMerger = TRUE, revenue = ces)
    ## A prior exit leaves an NA price in the promoted pre-state. Keep its
    ## zero output out of the expanded market's inside-share normalization.
    entrant_shares[!model@subset] <- 0
    model@shares <- entrant_shares
    # Entry changes the lineup. A trial rate cannot create or remove an outside option.
    if (!class(model)[1L] %in% .combination_classes) model@shareInside <- ifelse(
        isTRUE(all.equal(sum(entrant_shares), 1, check.names = FALSE, tolerance = 1e-3)),
        1, sum(entrant_shares)
    )

    old_diversion <- model@diversion
    expanded_diversion <- matrix(NA_real_, nrow = n + 1L, ncol = n + 1L)
    if (nrow(old_diversion) == n && ncol(old_diversion) == n) {
        expanded_diversion[seq_len(n), seq_len(n)] <- old_diversion
    }
    diag(expanded_diversion) <- -1
    model@diversion <- expanded_diversion

    model
})

## Compatibility helper for direct legacy objects that do not carry the
## internal cost state.  The architecture path uses the supplied entrant cost
## directly whenever that state is available.
setGeneric(".entrant_cost_delta", function(model, entrant) {
    standardGeneric(".entrant_cost_delta")
})

setMethod(".entrant_cost_delta", "Logit", function(model, entrant) {
    idx <- match(entrant@label, model@labels)
    implied_mc_pre <- calcMC(model, preMerger = TRUE)[idx]
    if (!is.finite(implied_mc_pre) || implied_mc_pre <= 0) {
        stop("entry could not derive a consistent pre-entry marginal cost for entrant '",
             entrant@label, "'; check 'meanval' and 'priceStart'")
    }
    entrant@cost / implied_mc_pre - 1
})

## Apply a proportional attractiveness shock for the named products.  The
## demand-specific methods below map that shock into each model's structural
## mean-value normalization.  `meanval` is not a Pre/Post-paired slot, so the
## change persists through promotion and compounds across sequential steps.
setGeneric(".apply_quality", function(model, quality) {
    standardGeneric(".apply_quality")
})

setMethod(".apply_quality", "Logit", function(model, quality) {
    .require_quality_supported(model, "quality")
    if (is.null(names(quality)) || any(!nzchar(names(quality)))) {
        stop("'quality' must be a named numeric vector (product label = proportional change)")
    }
    unknown <- setdiff(names(quality), model@labels)
    if (length(unknown)) {
        stop("'quality' references unknown product label(s): ", paste(unknown, collapse = ", "))
    }
    active_labels <- model@labels[model@subset]
    exited <- setdiff(names(quality), active_labels)
    if (length(exited)) {
        stop("'quality' references product(s) that are not active (exited or not yet entered): ",
             paste(exited, collapse = ", "))
    }
    if (any(!is.finite(quality) | quality <= -1)) {
        stop("'quality' values must be greater than -1 for Logit demand")
    }
    meanval <- model@slopes$meanval
    idx <- match(names(quality), model@labels)
    ## Logit stores utility, including in ALM and auction models. Shift
    ## log choice weights, allowing for the within-nest utility scale.
    scale <- if (methods::is(model, "LogitNests")) {
        model@slopes$sigma[model@nests[idx]]
    } else 1
    meanval[idx] <- meanval[idx] + scale * log1p(quality)
    model@slopes$meanval <- meanval
    model
})

## LogitBLP nests utility through sigmaNest before exponentiating
## (calcShares,LogitBLP computes exp(util / sigmaNest)), unlike flat Logit's
## bare exp(util). A proportional choice-weight change of (1 + quality)
## therefore requires meanval_new <- meanval_old + sigmaNest * log1p(quality)
## rather than flat Logit's meanval_old + log1p(quality) -- the two
## coincide only in the unnested sigmaNest = 1 limit. Without this override,
## S4 dispatch on inherited "Logit" would silently apply the unscaled
## shift, which is wrong by a factor of 1/sigmaNest for any nested fit.
setMethod(".apply_quality", "LogitBLP", function(model, quality) {
    .require_quality_supported(model, "quality")
    if (is.null(names(quality)) || any(!nzchar(names(quality)))) {
        stop("'quality' must be a named numeric vector (product label = proportional change)")
    }
    unknown <- setdiff(names(quality), model@labels)
    if (length(unknown)) {
        stop("'quality' references unknown product label(s): ", paste(unknown, collapse = ", "))
    }
    active_labels <- model@labels[model@subset]
    exited <- setdiff(names(quality), active_labels)
    if (length(exited)) {
        stop("'quality' references product(s) that are not active (exited or not yet entered): ",
             paste(exited, collapse = ", "))
    }
    if (any(!is.finite(quality) | quality <= -1)) {
        stop("'quality' values must be greater than -1 for Logit demand")
    }
    sigmaNest <- model@slopes$sigmaNest
    if (is.null(sigmaNest)) sigmaNest <- 1
    meanval <- model@slopes$meanval
    idx <- match(names(quality), model@labels)
    meanval[idx] <- meanval[idx] + sigmaNest * log1p(quality)
    model@slopes$meanval <- meanval
    model
})

## CES mean values enter as positive multiplicative demand weights, so retain
## the proportional convention directly for that demand family.
setMethod(".apply_quality", "CES", function(model, quality) {
    .require_quality_supported(model, "quality")
    if (is.null(names(quality)) || any(!nzchar(names(quality)))) {
        stop("'quality' must be a named numeric vector (product label = proportional change)")
    }
    unknown <- setdiff(names(quality), model@labels)
    if (length(unknown)) {
        stop("'quality' references unknown product label(s): ", paste(unknown, collapse = ", "))
    }
    active_labels <- model@labels[model@subset]
    exited <- setdiff(names(quality), active_labels)
    if (length(exited)) {
        stop("'quality' references product(s) that are not active (exited or not yet entered): ",
             paste(exited, collapse = ", "))
    }
    if (any(!is.finite(quality) | quality <= -1)) {
        stop("'quality' values must be finite and greater than -1")
    }
    meanval <- model@slopes$meanval
    idx <- match(names(quality), model@labels)
    meanval[idx] <- meanval[idx] * (1 + quality)
    model@slopes$meanval <- meanval
    model
})

.combination_classes <- c("Logit", "LogitALM", "LogitNests", "LogitNestsALM")

.combine_options <- function(combine) {
    if (identical(combine, TRUE)) return(list())
    fields <- c("products", "label", "meanval", "cost", "nest")
    if (!is.list(combine) || is.null(combine) ||
        length(names(combine)) != length(combine) || anyDuplicated(names(combine)) ||
        !all(names(combine) %in% fields)) {
        stop("'combine' must be FALSE, TRUE, or a named list of ",
             paste(fields, collapse = ", "))
    }
    combine
}

.combination_owners <- function(ownership, labels) {
    if (is.matrix(ownership)) {
        groups <- max.col(ownership, ties.method = "first")
        if (!.ownership_matches_ids(ownership, groups))
            stop("Product combination requires full common ownership")
        return(labels[groups])
    }
    if (length(ownership) != length(labels) || anyNA(ownership) ||
        any(!nzchar(as.character(ownership))))
        stop("Supply valid owners for the current product lineup")
    as.character(ownership)
}

#' Resolve a product combination for a counterfactual step
#'
#' Extensions can use the same source-product selection, ownership and demand
#' rules as the Bertrand Logit simulator before applying their own policies.
#' @param model A flat or nested Bertrand Logit model at the start of the step.
#'   Its pre-state holds the current prices, costs, and ownership.
#' @param step A CounterfactualStep. Steps without combination pass through.
#' @param costs Current per-product marginal costs (marginal values for input buyers), in model label order. A
#'   tariff adapter supplies physical costs before applying its policy wedge.
#' @return The step with combination expanded into entry, exit and ownership.
#' @export
resolve_product_combination <- function(model, step, costs = model@mcPre) {
    changes <- step@changes
    opts <- changes$combine
    if (is.null(opts)) return(step)
    if (!class(model)[1L] %in% .combination_classes)
        stop("Product combination requires flat or nested Bertrand Logit")
    labels <- model@labels
    if (!is.numeric(costs) || length(costs) != length(labels))
        stop("Supply one current cost per product in model label order")
    active <- model@subset
    before <- .model_owner_ids(model)
    if (is.null(before)) before <- .combination_owners(model@ownerPre, labels)
    after <- before
    if (!is.null(changes$ownership))
        after <- .combination_owners(.resolve_step_ownership(model, changes$ownership), labels)

    groups <- split(which(active), after[active])
    merged <- Filter(function(i) length(unique(before[i])) > 1L, groups)
    products <- opts$products
    if (is.null(products)) {
        if (length(merged) != 1L || length(unique(before[merged[[1L]]])) != 2L)
            stop("Select source products explicitly with combine = list(products = ...)")
        participants <- unique(before[merged[[1L]]])
        idx <- which(active & before %in% participants)
        if (length(idx) > 2L)
            warning("Combining both firms' full portfolios: ", paste(labels[idx], collapse = ", "),
                    ". Select products explicitly with combine = list(products = ...) to confirm or narrow the selection.",
                    call. = FALSE)
        products <- labels[idx]
    }
    if (!is.character(products) || length(products) < 2L || anyDuplicated(products) ||
        !all(products %in% labels[active]))
        stop("'combine$products' must name at least two distinct active products")
    # Current lineup order makes the generated label independent of argument order.
    idx <- which(labels %in% products)
    if (length(unique(after[idx])) != 1L) {
        # A named transfer may identify the parties using only one source
        # product. Other selected offerings transfer to that same merged firm.
        parties <- unique(before[idx])
        matches <- Filter(function(i) setequal(before[i], parties), merged)
        if (length(parties) != 2L || length(matches) != 1L)
            stop("The source products must share an owner after combination")
        destination <- after[matches[[1L]][1L]]
        remaining <- idx[after[idx] != destination]
        conflicts <- if (is.matrix(changes$ownership)) {
            # Matrix group IDs are representative products, not original firm names.
            any(after[remaining] %in% names(merged))
        } else any(after[remaining] != before[remaining])
        if (conflicts)
            stop("Source products have conflicting post-combination ownership assignments")
        after[idx] <- destination
    }

    nest <- opts$nest
    if (methods::is(model, "LogitNests")) {
        source_nests <- as.character(model@nests[idx])
        if (is.null(nest)) {
            candidates <- unique(source_nests)
            if (length(candidates) > 1L) {
                shares <- calcShares(model, preMerger = TRUE, revenue = FALSE)[idx]
                if (any(!is.finite(shares))) stop("Cannot rank source products by quantity share")
                largest <- max(shares)
                tied <- abs(shares - largest) <= sqrt(.Machine$double.eps) * largest
                candidates <- unique(source_nests[tied])
                if (length(candidates) > 1L)
                    stop("Specify 'combine$nest' for a cross-nest quantity-share tie")
            }
            nest <- candidates
        }
    } else if (!is.null(nest)) stop("'combine$nest' requires nested Logit")
    label <- opts$label
    if (is.null(label)) label <- paste(labels[idx], collapse = " + ")
    meanval <- opts$meanval
    if (is.null(meanval)) meanval <- max(model@slopes$meanval[idx])
    cost <- opts$cost
    if (is.null(cost)) cost <- if (model@output) min(costs[idx]) else max(costs[idx])
    replacement <- entrant(label, meanval, cost, nest = nest)

    changes$entry <- c(changes$entry, list(replacement))
    .validate_entry_labels(changes$entry)
    expanded_labels <- c(labels, vapply(changes$entry, methods::slot, character(1), "label"))
    keep <- .counterfactual_subset(changes$exit, length(expanded_labels), expanded_labels)
    changes$exit <- union(labels[idx], expanded_labels[!keep])
    changes$ownership <- c(stats::setNames(after[active], labels[active]),
                           stats::setNames(after[idx[1L]], label))
    changes$combine <- NULL
    step@changes <- changes
    step
}
