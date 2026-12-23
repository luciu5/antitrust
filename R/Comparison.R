# Extraction is local to each result. Only the collector chooses endpoints.
#' @export
setGeneric("comparison_data", function(object, request)
    standardGeneric("comparison_data"), signature = "object")

#' @export
comparison_state <- function(id, price, quantity = NULL, profit = NULL,
                             government_revenue = NULL, active = TRUE,
                             market = "market", tier = "single", weight = quantity,
                             price_unit = "price", margin = NULL) {
    n <- length(id)
    measure <- function(x) {
        if (is.null(x)) return(rep(NA_real_, n))
        if (!is.numeric(x) || length(x) != n) stop("Expected one measurement per product")
        as.numeric(x)
    }
    if (!n || !is.logical(active) || anyNA(active) ||
        any(!lengths(list(active, market, tier, price_unit)) %in% c(1L, n)))
        stop("Invalid activity or market metadata")
    x <- data.frame(id = as.character(id), market = as.character(market), tier, active,
                    price_unit, price = measure(price), quantity = measure(quantity),
                    profit = measure(profit), government_revenue = measure(government_revenue),
                    weight = measure(weight), margin = measure(margin), row.names = NULL)
    keys <- x[c("market","tier","id")]
    if (anyNA(keys) || any(!nzchar(trimws(as.matrix(keys)))) || anyDuplicated(keys))
        stop("Supply distinct product identifiers within each market and tier")
    x
}

#' @export
comparison_bertrand <- function(object, request) {
    base <- attr(object, "equilibrium_baseline", exact = TRUE)
    state <- function(x, pre) {
        p <- if (pre) x@pricePre else x@pricePost
        active <- if (pre) attr(x, "antitrust_subset_pre", exact = TRUE) else x@subset
        if (is.null(active)) active <- rep(TRUE, length(p))
        if (!length(p) || any(!is.finite(p[active]))) stop("Supply a solved price equilibrium")
        q <- calcQuantities(x, preMerger = pre)
        w <- if (all(is.na(q))) calcShares(x, preMerger = pre, revenue = FALSE) else q
        ps <- if (!all(is.na(q))) calcProducerSurplus(x, preMerger = pre)
        comparison_state(x@labels, p, q, ps, active = active, weight = w,
                         price_unit = if (x@output) "price" else "input price",
                         margin = calcMargins(x, preMerger = pre, level = FALSE))
    }
    # Linear demand is already expressed in quantities, with no market-size slot.
    sized <- if (methods::is(object, "Linear")) TRUE else if (methods::is(object, "AIDS"))
        is.finite(object@insideSize) else is.finite(object@mktSize)
    cv <- if ("consumer_welfare" %in% request$outcomes && request$market &&
              is.null(base) && isTRUE(object@output) && sized &&
              !(methods::is(object, "CES") && is.null(object@slopes$alpha)))
        -.path_cv(object) else NA_real_
    list(pre = state(if (is.null(base)) object else base, TRUE),
         post = state(object, FALSE), welfare = cv)
}

#' @export
setMethod("comparison_data", "Bertrand", function(object, request) {
    if (!class(object)[1L] %in% c("Linear","Logit","LogitNests","CES","CESNests","AIDS",
          "LogitALM","CESALM","LogitCournotALM","CESCournotALM","LogitNestsALM",
          "Auction2ndLogit","Auction2ndLogitALM",
          "LogitCournot","CESCournot","MonComLogit","MonComCES"))
        stop("Unsupported Bertrand subclass")
    comparison_bertrand(object, request)
})

#' @export
setMethod("comparison_data", "Cournot", function(object, request) {
    if (!class(object)[1L] %in% c("Cournot","Stackelberg")) stop("Unsupported plant model")
    state <- function(pre) {
        q <- if (pre) object@quantityPre else object@quantityPost
        p <- if (pre) object@pricePre else object@pricePost
        active <- .path_active(object, pre)
        x <- comparison_state(object@labels[[2L]], p, colSums(q), active = active)
        # Plant costs may be joint across products.
        attr(x, "total_profit") <- sum(x$quantity[active] * p[active] *
            rep_len(getRetention(object, pre), length(p))[active]) - sum(calcVC(object, pre))
        x
    }
    list(pre = state(TRUE), post = state(FALSE), welfare = -sum(CV(object)))
})

#' @export
setMethod("comparison_data", "CounterfactualPath", function(object, request) {
    steps <- lapply(object@results, .extract_comparison, request = request)
    # Re-evaluate compensation once across the requested endpoints only
    # when the primitives have not changed along the intervening path.
    changed <- vapply(object@steps, function(s)
        any(c("entry", "quality", "combine") %in% names(s@changes)), logical(1))
    if (request$market && "consumer_welfare" %in% request$outcomes) {
        for (j in seq_along(steps)) {
            model <- object@results[[j]]
            if (j == 1L || any(changed[seq_len(j)])) next
            if (identical(class(model)[1L], "Linear")) {
                model@pricePre <- steps[[1L]]$pre$price
                steps[[j]]$initial_welfare <- -.path_cv(model)
            }
            if (class(model)[1L] %in% c("Logit","LogitCournot","MonComLogit") &&
                isTRUE(model@output) && is.finite(model@mktSize)) {
                model@pricePre <- steps[[1L]]$pre$price
                steps[[j]]$initial_welfare <- -CV(model, subsetPre = steps[[1L]]$pre$active)
            }
        }
    }
    list(steps = steps,
         labels = vapply(object@steps, .step_label, character(1)))
})

.extract_comparison <- function(object, request) {
    x <- comparison_data(object, request)
    x$result_class <- class(object)[1L]
    if (is.null(x$model)) {
        matches <- Filter(function(entry) identical(entry$class, x$result_class),
                          .model_registry())
        x$model <- if (length(matches) == 1L) matches[[1L]]$id else x$result_class
    }
    x
}

.stage_number <- function(x, labels) {
    if (is.character(x) && length(x) == 1L) x <- which(labels == x)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
        x > length(labels) || x != floor(x)) stop("Supply an existing step number or unique label")
    as.integer(x)
}

# Retain all basket items. In particular an entrant has no initial price.
.price_pair <- function(a, b, index) {
    w <- if (index == "paasche") b else a
    keep <- w$active %in% TRUE & (is.na(w$weight) | w$weight != 0)
    q <- w$weight[keep]
    if (!length(q) || any(!is.finite(q) | q < 0) ||
        !isTRUE(all(a$active[keep] & b$active[keep]))) return(c(NA_real_, NA_real_))
    c(sum(a$price[keep] * q), sum(b$price[keep] * q)) / sum(q)
}

.compare_pair <- function(a, b, request, welfare = NA_real_) {
    keys <- unique(rbind(a[c("market","tier")], b[c("market","tier")]))
    if (!is.null(request$tier)) keys <- keys[keys$tier == request$tier, , drop = FALSE]
    if (!nrow(keys)) stop("No results for requested tier")
    do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
        part <- function(x) x[x$market == keys$market[i] & x$tier == keys$tier[i], , drop = FALSE]
        u <- part(a)
        v <- part(b)
        id <- union(u$id, v$id)
        x <- u[match(id, u$id), ]
        y <- v[match(id, v$id), ]
        units <- unique(c(u$price_unit, v$price_unit))
        if (length(units) != 1L) stop("Incompatible price units")
        agg <- request$market
        active <- function(z) if (agg) any(z$active %in% TRUE) else z$active %in% TRUE
        do.call(rbind, lapply(request$outcomes, function(outcome) {
            value <- function(z) {
                if (outcome == "consumer_welfare") return(NA_real_)
                if (!agg) return(ifelse(z$active, z[[outcome]], NA_real_))
                if (!active(z) || outcome == "margin") return(NA_real_)
                if (outcome == "profit" && !is.null(attr(z, "total_profit")))
                    return(attr(z, "total_profit"))
                sum(z[[outcome]][z$active %in% TRUE])
            }
            basis <- if (agg) "total" else "product"
            if (agg && outcome == "price") {
                levels <- .price_pair(x, y, request$index)
                pre <- levels[1L]
                post <- levels[2L]
                basis <- request$index
            } else {
                pre <- value(x)
                post <- value(y)
            }
            delta <- post - pre
            if (outcome == "consumer_welfare") {
                basis <- "monetary change"
                if (agg && keys$tier[i] %in% c("single","down") && length(welfare) == 1L)
                    delta <- welfare
            }
            if (!agg && outcome == "consumer_welfare") {
                pre <- post <- delta <- rep(NA_real_, length(id))
            }
            ok <- is.finite(delta)
            reason <- ifelse(ok, NA_character_, "measure unavailable for these states or scope")
            if (!agg) reason <- ifelse(!active(x), "absent at reference",
                                       ifelse(!active(y), "absent at target", reason))
            data.frame(market = keys$market[i], tier = keys$tier[i],
                entity_type = if (agg) "market" else "product",
                entity_id = if (agg) keys$market[i] else id, outcome, basis,
                unit = switch(outcome, price = units, quantity = if (units == "rate (%)") "billions" else "units", margin = "fraction", "currency"),
                active_pre = active(x), active_post = active(y), pre, post, delta,
                pct = ifelse(ok & pre > 0, 100 * delta / pre, NA_real_),
                status = ifelse(ok, "ok", "unavailable"), reason, row.names = NULL)
        }))
    }))
}

.compare_steps <- function(x, request) {
    steps <- if (is.null(x$steps)) list(x) else x$steps
    n <- length(steps)
    if (!n) stop("No solved stages")
    if (is.null(x$steps) && (!is.null(request$from) || !is.null(request$to)))
        stop("Step selectors require a path")
    labels <- if (is.null(x$labels)) rep(NA_character_, n) else x$labels
    label <- function(j) if (j == 0L) "initial" else labels[[j]]
    final <- request$reference == "final"
    targets <- if (final) n else seq_len(n)
    if (!is.null(request$to)) targets <- .stage_number(request$to, labels)
    do.call(rbind, lapply(targets, function(j) {
        k <- if (request$reference == "previous") j - 1L else 0L
        if (!is.null(request$from)) k <- .stage_number(request$from, labels)
        if (j <= k) stop("Target step must follow reference step")
        s <- steps[[j]]
        base <- if (k == 0L) steps[[1L]]$pre else steps[[k]]$post
        welfare <- if (j == k + 1L) s$welfare else if (k == 0L) s$initial_welfare else NA_real_
        z <- .compare_pair(if (final) s$post else base, s$post, request, welfare)
        z$step <- j
        z$step_label <- label(j)
        z$reference_step <- k
        z$reference_label <- label(k)
        if (final) {
            level <- z$outcome != "consumer_welfare"
            z$pre <- NA_real_
            z$active_pre <- NA
            z$reason[!z$active_post] <- "absent at target"
            z$delta[level] <- z$pct[level] <- NA_real_
            z$reference_step[level] <- j
            z$reference_label[level] <- label(j)
            z$basis[level & z$outcome == "price" & request$market] <- "final quantity-weighted mean"
            z$basis[!level] <- "change from own initial"
        }
        data.frame(result_class = s$result_class, model = if (is.null(s$model)) s$result_class else s$model, z)
    }))
}

.compare_draws <- function(x, request) {
    valid <- Filter(Negate(is.null), x$draws)
    if (!length(valid)) stop("No valid draws")
    rows <- lapply(valid, .compare_steps, request = request)
    z <- rows[[1L]]
    key <- c("step","market","tier","entity_id","outcome","unit","basis")
    if (!all(vapply(rows, function(y) identical(y[key], z[key]), logical(1))))
        stop("Draws have different entity keys or units")
    for (field in c("pre","post","delta","pct")) {
        m <- do.call(cbind, lapply(rows, "[[", field))
        z[[field]] <- rowMeans(m)
    }
    z$n_requested <- length(x$draws)
    z$n_valid <- length(valid)
    missing <- !is.finite(ifelse(z$basis == "change from own initial" |
        request$reference != "final", z$delta, z$post))
    z$status[missing] <- "unavailable"
    z$reason[missing & is.na(z$reason)] <- "measure missing in a successful draw"
    z
}

#' @export
compare <- function(..., outcomes = c("price","quantity","profit","consumer_welfare",
                                      "government_revenue"),
                    market = TRUE, reference = c("auto","initial","previous","final"),
                    tier = NULL, scenario = NULL, index = c("paasche","laspeyres"),
                    from = NULL, to = NULL) {
    inputs <- list(...)
    if (length(inputs) == 1L && is.list(inputs[[1L]]) && !isS4(inputs[[1L]]))
        inputs <- inputs[[1L]]
    if (length(inputs) == 1L && is.null(names(inputs))) names(inputs) <- "object_1"
    ids <- names(inputs)
    if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
        stop("Supply uniquely named results")
    if (!is.logical(market) || length(market) != 1L || is.na(market))
        stop("market must be TRUE or FALSE")
    if (!is.null(tier) && (!is.character(tier) || length(tier) != 1L || is.na(tier)))
        stop("Supply one tier")
    if (!is.character(outcomes) || !length(outcomes) || anyDuplicated(outcomes) ||
        !all(outcomes %in% c("price","quantity","profit","consumer_welfare","government_revenue","margin")))
        stop("Unknown or repeated outcome")
    if (is.null(scenario)) scenario <- NA_character_
    if (!is.character(scenario)) stop("Supply character scenario labels")
    if (length(scenario) == 1L && is.null(names(scenario))) scenario <- rep(scenario, length(ids))
    else if (length(scenario) == length(ids) && setequal(names(scenario), ids))
        scenario <- scenario[ids]
    else stop("Supply one scenario or name each scenario by object")
    reference <- match.arg(reference)
    if (!is.null(from) || !is.null(to)) {
        if (reference != "auto") stop("Choose reference or step selectors")
        reference <- "initial"
    }
    if (reference == "auto") reference <- if (length(ids) > 1L) "final" else "initial"
    request <- list(outcomes = outcomes, market = market, tier = tier,
                    index = match.arg(index), reference = reference, from = from, to = to)
    out <- do.call(rbind, lapply(seq_along(ids), function(i) tryCatch({
        object <- inputs[[i]]
        x <- .extract_comparison(object, request)
        if (!is.null(x$markets)) {
            z <- do.call(rbind, lapply(names(x$markets), function(id) {
                y <- .compare_draws(x$markets[[id]], request)
                y$market <- id
                if (market) y$entity_id <- id
                y
            }))
        } else if (!is.null(x$draws)) z <- .compare_draws(x, request) else {
            z <- .compare_steps(x, request)
            z$n_requested <- z$n_valid <- NA_integer_
        }
        data.frame(object = ids[i], object_class = class(object)[1L],
                   scenario = unname(scenario[i]), reference, z, row.names = NULL)
    }, error = function(e) stop(ids[i], " (", class(inputs[[i]])[1L], "): ",
                                 conditionMessage(e), call. = FALSE))))
    rownames(out) <- NULL
    class(out) <- c("io_comparison","data.frame")
    out
}

#' @export
print.io_comparison <- function(x, ...) {
    d <- as.data.frame(x)
    cols <- c("object","step","market","tier","entity_id","scenario","reference","reference_step",
              "outcome","post","delta","pct","unit")
    if (!all(cols %in% names(d)) || !nrow(d) || length(unique(d$reference)) != 1L)
        return(NextMethod())
    final <- d$reference[1L] == "final"
    keys <- cols[1:6]
    if (!final) keys <- c(keys, "reference_step")
    percent <- !final & d$outcome %in% c("price","quantity")
    d$value <- ifelse(percent, d$pct, ifelse(final & d$outcome != "consumer_welfare", d$post, d$delta))
    d$field <- paste0(d$outcome, ifelse(percent, "_pct", ifelse(final &
        d$outcome != "consumer_welfare", "", "_change")))
    if (all(is.na(d$scenario))) keys <- setdiff(keys, "scenario")
    d$scenario[is.na(d$scenario)] <- ""
    wide <- stats::reshape(d[c(keys,"field","value")], idvar = keys,
                           timevar = "field", direction = "wide")
    names(wide) <- sub("^value[.]","", names(wide))
    rownames(wide) <- NULL
    print(wide, ...)
    invisible(x)
}
