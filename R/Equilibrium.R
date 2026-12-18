# Only use a price Hessian for unconstrained price setters. In particular,
# Cournot, bargaining and auction objects also inherit from Logit.
.eq_family <- function(x) {
    .eq_class_family(class(x)[1L])
}

.eq_class_family <- function(cls) {
    if (cls %in% c("Cournot", "Stackelberg", "TariffCournot")) return("quantity")
    if (cls %in% c("Logit", "LogitALM", "LogitNests", "LogitNestsALM", "LogitBLP", "CES",
                   "CESALM", "CESNests", "Linear", "LogLin", "TariffLogit",
                   "TariffCES", "TariffLogitBLP")) return("price")
    if (cls %in% c("LogitCap", "LogitCapALM", "QuotaLogit")) return("capacity")
    if (cls %in% c("LogitCournot", "LogitCournotALM", "CESCournot", "CESCournotALM",
                   "CournotBLP", "MonComLogit", "MonComCES", "MonComBLP",
                   "TariffMonComLogit", "TariffMonComCES", "TariffLogitCournot",
                   "TariffLogitCournotALM", "TariffCournotBLP")) return("margin")
    if (cls %in% c("Auction2ndLogit", "Auction2ndCES", "Auction2ndBLP",
                   "Auction2ndLogitALM", "Auction2ndCESALM", "BargainingLogit",
                   "BargainingLogitALM", "BargainingCES", "BargainingCESALM",
                   "Bargaining2ndLogit", "Bargaining2ndCES", "BargainingBLP",
                   "Tariff2ndLogit", "TariffAuction2ndBLP", "TariffBargainingLogit",
                   "TariffBargainingCES", "TariffBargainingBLP")) return("payment")
    "unsupported"
}

.eq_row <- function(check, value = NA_real_, tolerance = NA_real_,
                    status = NULL, product = NA_character_, message = "") {
    if (is.null(status))
        status <- ifelse(is.finite(value) & value <= tolerance, "pass", "fail")
    data.frame(check, product, value = as.numeric(value), tolerance, status,
               message, stringsAsFactors = FALSE, row.names = NULL)
}

.eq_unavailable_max <- function(object) {
    warning("Own-profit curvature check unavailable for ", class(object)[1L],
            "; no local maximum certified.", call. = FALSE)
}

.eq_profit <- function(x, pre, active, p, tol) {
    unavailable <- function(reason)
        .eq_row("curvature", status = "unavailable", message = reason)
    if (.eq_family(x) != "price")
        return(unavailable("Requires unconstrained Bertrand pricing"))
    own <- if (pre) x@ownerPre else x@ownerPost
    own <- own[active, active, drop = FALSE]
    groups <- unique(own)
    if (!all(own %in% 0:1) || !all(diag(own) == 1) ||
        !all(colSums(groups) == 1))
        return(unavailable("Requires disjoint, wholly owned portfolios"))
    cost <- (if (pre) x@mcPre else x@mcPost)[active]
    keep <- getRetention(x, pre)[active]
    sign <- if (x@output) 1 else -1
    if (!pre) x@subset <- active
    # Use a fixed market scale. CES quantities per unit of total expenditure
    # are revenue shares divided by prices, not conditional quantity shares.
    do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
        idx <- which(groups[i, ] == 1)
        labels <- paste(x@labels[active][idx], collapse = ", ")
        profit <- function(v) {
            candidate <- p
            candidate[idx] <- v
            if (pre) x@pricePre[active] <- candidate else x@pricePost[active] <- candidate
            q <- if (methods::is(x, "CES")) {
                calcShares(x, pre, revenue = TRUE)[active] / candidate
            } else if (methods::is(x, "Logit")) {
                calcShares(x, pre, revenue = FALSE)[active]
            } else calcQuantities(x, pre)[active]
            sum(sign * keep[idx] * (v - cost[idx]) * q[idx])
        }
        tryCatch({
            grad <- numDeriv::grad(profit, p[idx])
            h <- numDeriv::hessian(profit, p[idx])
            top <- max(eigen(h, symmetric = TRUE, only.values = TRUE)$values)
            rbind(.eq_row("profit_gradient", max(abs(grad)), tol, product = labels),
                  .eq_row("curvature", top, tol, product = labels,
                          status = if (top > tol) "fail" else if (top < -tol)
                              "pass" else "inconclusive"))
        }, error = function(e) unavailable(conditionMessage(e)))
    }))
}

.eq_warn_max <- function(object, prices, pre, active) {
    checks <- .eq_profit(object, pre, active, prices, 1e-6)
    if (any(checks$status == "fail"))
        warning(if (pre) "Pre-merger" else "Post-merger",
                " prices fail the own-profit gradient or curvature check.",
                call. = FALSE)
    else if (any(checks$status != "pass")) .eq_unavailable_max(object)
    invisible(checks)
}

.eq_capacity <- function(x, pre, a, p, cost, tol) {
    cap <- (if (pre) x@capacitiesPre else x@capacitiesPost)[a]
    own <- (if (pre) x@ownerPre else x@ownerPost)[a, a, drop = FALSE]
    own <- .retention_owner_bertrand(own, getRetention(x, pre)[a])
    q <- calcQuantities(x, pre)[a]
    slack <- (cap - q) / x@insideSize
    # Use the solver's sign convention. At a binding limit the ordinary
    # derivative need not vanish. Infinite capacities have no multiplier.
    if (x@output) {
        s <- calcShares(x, pre, revenue = TRUE)[a]
        e <- elast(x, pre)[a, a, drop = FALSE]
        g <- s * diag(own) + drop((t(e) * own) %*% ((1 - cost / p) * s))
    } else {
        s <- calcShares(x, pre, revenue = FALSE)[a]
        d <- x@mktSize * x@slopes$alpha * (diag(s, length(s)) - tcrossprod(s))
        g <- q - drop((t(d) * own) %*% (cost - p))
    }
    finite <- is.finite(cap)
    residual <- g
    residual[finite] <- g[finite] - slack[finite] +
        sqrt(g[finite]^2 + slack[finite]^2)
    rbind(.eq_row("capacity", pmax(0, -slack), tol, product = x@labels[a]),
          .eq_row("complementarity", abs(residual), tol, product = x@labels[a]))
}

.eq_state <- function(x, pre, level, tol) {
    family <- .eq_family(x)
    if (family == "quantity") return(.eq_quantity(x, pre, tol))
    if (family == "unsupported")
        return(.eq_row("stationarity", status = "unavailable",
                       message = paste("Unsupported model", class(x)[1L])))
    a <- if (pre) attr(x, "antitrust_subset_pre", exact = TRUE) else x@subset
    if (is.null(a)) a <- rep(TRUE, length(x@prices))
    p <- (if (pre) x@pricePre else x@pricePost)[a]
    cost <- (if (pre) x@mcPre else x@mcPost)[a]
    if (!any(a) || length(p) != sum(a) || length(cost) != sum(a) ||
        any(!is.finite(c(p, cost))))
        return(.eq_row("finite_solution", status = "fail",
                       message = "Missing active prices or costs"))
    rows <- .eq_row("finite_solution", status = "pass")
    if ("tariffPre" %in% methods::slotNames(x)) {
        tariff <- if (pre) x@tariffPre else x@tariffPost
        wedge <- abs(getRetention(x, pre)[a] - (1 - tariff[a]))
        rows <- rbind(rows, .eq_row("tariff_retention", wedge, tol, product = x@labels[a]))
    }
    if (methods::is(x, "CES") || methods::is(x, "LogLin"))
        rows <- rbind(rows, .eq_row("positive_prices", status =
            if (all(p > 0)) "pass" else "fail"))
    s <- calcShares(x, pre, revenue = methods::is(x, "CES"))[a]
    rows <- rbind(rows, .eq_row("share_bounds", max(0, -s, sum(s) - 1), tol))
    if (family == "capacity") {
        rows <- rbind(rows, .eq_capacity(x, pre, a, p, cost, tol))
    } else {
        margin <- calcMargins(x, pre, level = TRUE)[a]
        observed <- if (x@output) p - cost else cost - p
        residual <- abs(observed - margin) / pmax(1, abs(p), abs(cost))
        name <- if (family == "payment") "payment_identity" else "stationarity"
        rows <- rbind(rows, .eq_row(name, residual, tol, product = x@labels[a]))
    }
    extra <- if (level == "full") .eq_profit(x, pre, a, p, tol) else
        .eq_row("curvature", status = "not_run")
    rbind(rows, extra)
}

#' Check stored market equilibria
#' @description Inspect stored market outcomes without fitting or solving again.
#' Use \code{\link{calcDiagnostics}} separately to compare fitted and observed moments.
#'
#' A fit supplies the baseline, a model result supplies both stages, and a path
#' supplies its initial state and each successive outcome. Checks cover
#' differentiated Bertrand models (Logit, CES, nested, BLP, Linear and LogLin),
#' differentiated Cournot and monopolistic competition, and Logit capacity limits.
#' Homogeneous Cournot and Stackelberg checks compare stored prices to inverse
#' demand and test plant output against physical marginal costs, excluding
#' numerical boundary penalties. These penalties can leave economic residuals
#' above tolerance even after solver convergence. Tariffs reduce retained
#' marginal revenue. At capacity, positive outputs must earn the same
#' nonnegative marginal profit and zero outputs may earn no more. Stackelberg
#' leaders anticipate the joint local response of interior followers. Binding
#' follower constraints, shared leader-follower ownership or a singular system
#' make this response unavailable.
#' For differentiated second-score auctions and bargaining, the payment
#' identity compares stored payments with the model-implied level margin.
#' It does not test strategic deviations. Compatible trade models use
#' effective costs and retained revenue.
#'
#' Stationarity compares actual and implied level margins divided by the maximum
#' of one, absolute price and absolute cost per active product. Capacity models
#' use feasibility and the solver's complementarity conditions instead.
#' The full check perturbs each wholly owned portfolio with rivals fixed under
#' unconstrained Bertrand pricing. It reports the largest absolute profit gradient
#' and largest own-profit Hessian eigenvalue. Logit profits use unit market size
#' and CES profits use unit expenditure. A near-zero eigenvalue is inconclusive.
#' Passing these local checks does not establish uniqueness or global optimality.
#' @param object A structural fit, model result or counterfactual path.
#' @param level Use "full" to also differentiate own-portfolio profits.
#' @param tolerance Positive numerical tolerance.
#' @return A data frame with stage, check, product or portfolio, value, tolerance,
#' status and message. Only \code{pass} denotes a passed check. Other statuses
#' are \code{fail}, \code{error}, \code{inconclusive}, \code{not_run} and
#' \code{unavailable}. Unsupported models report unavailable.
#' @seealso For a comparison with \code{\link{calcDiagnostics}}, see \dQuote{Calibration fit and diversion} in \code{vignette("Workflow", package = "antitrust")}.
#' For batch screening, see \dQuote{Merger screens across synthetic markets} in \code{vignette("Models", package = "antitrust")}.
#' @examples
#' fit <- calibrate("logit", "bertrand", prices = c(2, 2.2, 2.5),
#'   shares = c(.35, .25, .20), margins = c(.40, .35, .30),
#'   ownerPre = LETTERS[1:3], insideSize = 100)
#' result <- simulate(fit, counterfactual(ownership = c("A", "A", "C")))
#' checks <- checkEquilibrium(result, "full")
#' checks[checks$stage == "post", ]
#' @export
setGeneric("checkEquilibrium", function(object, level = c("basic", "full"),
                                        tolerance = 1e-6)
    standardGeneric("checkEquilibrium"), signature = "object",
    useAsDefault = function(object, level = c("basic", "full"), tolerance = 1e-6) {
        level <- match.arg(level)
        if (!is.numeric(tolerance) || length(tolerance) != 1L ||
            !is.finite(tolerance) || tolerance <= 0) stop("Invalid tolerance")
        check <- function(x, pre, stage) {
            rows <- tryCatch(.eq_state(x, pre, level, tolerance),
                error = function(e) .eq_row("evaluation", status = "error",
                                             message = conditionMessage(e)))
            data.frame(stage, rows, row.names = NULL)
        }
        if (methods::is(object, "StructuralFit")) return(check(object@model, TRUE, "pre"))
        if (methods::is(object, "CounterfactualPath")) {
            stage_checks <- function(result, which, label) {
                rows <- checkEquilibrium(result, level, tolerance)
                # Some extensions store solved results in baseline-only fit wrappers.
                if (which == "post" && !any(rows$stage == which) &&
                    methods::is(result, "StructuralFit"))
                    rows <- checkEquilibrium(result@model, level, tolerance)
                rows <- rows[rows$stage == which, , drop = FALSE]
                if (!nrow(rows)) rows <- .eq_row("evaluation", status = "error",
                    message = paste("Missing", which, "diagnostics"))
                rows$stage <- label
                rows
            }
            steps <- lapply(seq_along(object@results), function(i)
                stage_checks(object@results[[i]], "post", paste0("step_", i)))
            return(do.call(rbind, c(list(stage_checks(object@initial, "pre", "pre")), steps)))
        }
        baseline <- attr(object, "equilibrium_baseline", exact = TRUE)
        if (is.null(baseline)) baseline <- object
        rbind(check(baseline, TRUE, "pre"), check(object, FALSE, "post"))
    })
