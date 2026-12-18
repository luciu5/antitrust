# Marginal revenue includes the price effect on every controlled plant.
# For leaders differentiate the *joint* follower equations J R = -B.
# Solve the transposed system once for all leaders' profit gradients.
.plant_mr <- function(q, p, dp, d2p, owner, leader, free, binding, dmc) {
    owned <- crossprod(owner, q)
    exposure <- sweep(owned, 2L, dp, "*")
    mr <- sweep(exposure, 2L, p, "+")
    if (is.null(leader)) return(mr)
    L <- which(leader, arr.ind = TRUE)
    F <- which(free & !leader, arr.ind = TRUE)
    if (!nrow(L) || !nrow(F)) return(mr)
    i <- F[, 1L]
    k <- F[, 2L]
    derivative <- function(j) {
        same_market <- outer(k, j[, 2L], "==")
        same_plant <- outer(i, j[, 1L], "==")
        same_market * (dp[k] + d2p[k] * owned[F] +
            dp[k] * t(owner[j[, 1L], i, drop = FALSE])) - same_plant * dmc[i]
    }
    J <- derivative(F)
    B <- derivative(L)
    # A binding plant redistributes output across its goods. Its total
    # output is locally fixed. One multiplier per plant enforces this.
    fixed <- intersect(which(binding), i)
    if (length(fixed)) {
        A <- outer(fixed, i, "==") * 1
        J <- rbind(cbind(J, -t(A)), cbind(A, matrix(0, length(fixed), length(fixed))))
        B <- rbind(B, outer(fixed, L[, 1L], "==") * 1)
    }
    # Own follower decisions satisfy the envelope condition.
    value <- exposure[L[, 1L], k, drop = FALSE]
    value[t(owner[i, L[, 1L], drop = FALSE]) == 1] <- 0
    value <- cbind(value, matrix(0, nrow(L), length(fixed)))
    adjoint <- tryCatch(solve(t(J), t(value)), error = function(e)
        stop("Singular joint follower response. Check ownership and plant costs.", call. = FALSE))
    mr[L] <- mr[L] - colSums(adjoint * B)
    mr
}

# Projection onto nonnegative plant quantities with a shared capacity.
.plant_project <- function(z, cap) {
    q <- pmax(z, 0)
    for (i in which(rowSums(q) > cap)) {
        u <- sort(q[i, ], decreasing = TRUE)
        shift <- max((cumsum(u) - cap[i]) / seq_along(u))
        q[i, ] <- pmax(q[i, ] - shift, 0)
    }
    q
}

.solve_plants <- function(object, pre, market, ...) {
    if (market) return(sum(if (pre) object@quantityPre else object@quantityPost, na.rm = TRUE))
    owner <- if (pre) object@ownerPre else object@ownerPost
    products <- if (pre) object@productsPre else object@productsPost
    cap <- if (pre) object@capacitiesPre else object@capacitiesPost
    if (anyNA(cap) || any(cap < 0)) stop("Plant capacities must be nonnegative numbers.")
    active <- products & cap > 0
    leader <- NULL
    if (methods::is(object, "Stackelberg")) {
        leader <- active & (if (pre) object@isLeaderPre else object@isLeaderPost)
    }
    q <- matrix(0, nrow(products), ncol(products), dimnames = object@labels)
    if (!any(active) && all(object@demand == "linear")) return(q)
    linear <- object@demand == "linear"
    if (any(!linear & colSums(active) == 0))
        stop("Log-linear inverse demand requires positive market output.")
    q[active] <- object@quantityStart[active]
    q[!is.finite(q)] <- 0
    q <- .plant_project(q, cap)
    scale <- max(object@quantities, na.rm = TRUE)
    for (j in which(!linear & colSums(q) == 0)) {
        rows <- which(active[, j])
        q[rows, j] <- pmin(scale, cap[rows] / ncol(q))
    }
    q <- .plant_project(q, cap)
    price_scale <- max(object@prices)
    direction <- if (object@output) 1 else -1
    b <- object@slopes
    a <- object@intercepts
    ctrl <- object@control.equ
    tol <- if (is.null(ctrl$tol)) 1e-8 else ctrl$tol
    limit <- if (is.null(ctrl$maxit)) 2000L else ctrl$maxit
    free <- active
    binding <- rep(FALSE, nrow(q))
    project <- function(z) {
        ans <- q
        ans[active] <- z * scale
        .plant_project(ans, cap)
    }
    # Normal map: q = projection(z), z - q = scaled marginal profit.
    # Unlike a penalty, the normal is exactly zero in the interior.
    residual <- function(z) {
        y <- project(z)
        Q <- colSums(y)
        Q[!linear] <- pmax(Q[!linear], scale * 1e-12)
        p <- ifelse(linear, a + b * Q, exp(a) * Q^b)
        dp <- ifelse(linear, b, b * p / Q)
        d2p <- ifelse(linear, 0, (b - 1) * dp / Q)
        if (pre) object@quantityPre <- y else object@quantityPost <- y
        mr <- .plant_mr(y, p, dp, d2p, owner, leader, free, binding, calcdMC(object, pre))
        gradient <- direction * (mr - calcMC(object, pre))
        z - y[active] / scale - gradient[active] / price_scale
    }
    start <- q[active] / scale
    # Recompute the local follower response if a plant hits a constraint.
    for (iteration in seq_len(length(start) + 2L)) {
        candidate <- tryCatch(nleqslv::nleqslv(start, residual, method = "Newton",
            control = list(ftol = min(1e-10, tol), maxit = limit, allowSingular = TRUE))$x,
            error = function(e) start)
        if (max(abs(residual(candidate))) > tol) {
            candidate <- BB::BBsolve(start, residual, quiet = TRUE, control = ctrl, ...)$par
        }
        if (max(abs(residual(candidate))) > tol)
            stop("Plant equilibrium did not converge to the constrained first-order conditions.")
        ans <- project(candidate)
        if (any(!linear & colSums(ans) <= 0))
            stop("Log-linear inverse demand requires positive market output.")
        if (is.null(leader) || !any(leader)) return(ans)
        next_free <- active & (leader | ans > 0)
        next_binding <- is.finite(cap) & rowSums(ans) >= cap - tol * scale &
            rowSums(next_free & !leader) > 0
        if (all(free == next_free) && all(binding == next_binding)) return(ans)
        free <- next_free
        binding <- next_binding
        start <- candidate
    }
    stop("Stackelberg follower constraints did not stabilize.")
}
