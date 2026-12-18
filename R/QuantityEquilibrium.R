# Differentiate the joint system of follower FOCs. A leader anticipates
# all followers' simultaneous reactions, including cross-plant ownership.
.eq_leader_gradient <- function(x, pre, q, active, owner, cap, dp, d2p, tol, gradient) {
    leader <- if (pre) x@isLeaderPre else x@isLeaderPost
    L <- which(active & leader, arr.ind = TRUE)
    extra <- matrix(0, nrow(q), ncol(q))
    follower <- active & !leader & cap > 0
    if (!nrow(L) || !any(follower)) return(extra)
    if (any(owner[L[,1], which(rowSums(follower) > 0), drop = FALSE] != 0)) return(NULL)
    # A strict zero or a binding single-good plant has locally fixed output.
    # Do not certify a response at a kink or with joint capacity allocation.
    fixed <- cap - rowSums(q) <= tol & rowSums(follower) > 0
    if (any(rowSums(follower)[fixed] > 1L) ||
        any(gradient[follower & fixed] <= tol) ||
        any(gradient[follower & !fixed & q <= tol] >= -tol)) return(NULL)
    F <- which(follower & !fixed & q > tol, arr.ind = TRUE)
    if (!nrow(F)) return(extra)
    owned <- crossprod(owner, q)
    dmc <- calcdMC(x, pre)
    # d(MR_f - MC_f)/dq_j, with marginal cost a function of plant output.
    jac <- function(J) {
        i <- F[,1]
        k <- F[,2]
        same <- outer(k, J[,2], "==")
        same * (dp[k] + d2p[k] * owned[F] +
            dp[k] * t(owner[J[,1], i, drop = FALSE])) -
            outer(i, J[,1], "==") * dmc[i]
    }
    response <- tryCatch(-solve(jac(F), jac(L)), error = function(e) NULL)
    if (is.null(response) || any(!is.finite(response))) return(NULL)
    extra[L] <- colSums(response * t(owned[L[,1], F[,2], drop = FALSE] *
        rep(dp[F[,2]], each = nrow(L))))
    extra
}

.eq_quantity <- function(x, pre, tol) {
    q <- if (pre) x@quantityPre else x@quantityPost
    active <- if (pre) x@productsPre else x@productsPost
    owner <- if (pre) x@ownerPre else x@ownerPost
    cap <- if (pre) x@capacitiesPre else x@capacitiesPost
    price <- if (pre) x@pricePre else x@pricePost
    costs <- if (pre) x@mcfunPre else x@mcfunPost
    q[!active & is.na(q)] <- 0
    if (!any(active) || any(!is.finite(c(q, price))) || any(q[!active] != 0))
        return(.eq_row("quantity_feasibility", Inf, tol))
    total <- colSums(q)
    used <- rowSums(q)
    gap <- cap - used
    rows <- .eq_row("quantity_feasibility", max(0, -q, -gap), tol)
    if (any(total <= 0 & x@demand != "linear"))
        return(rbind(rows, .eq_row("inverse_demand", Inf, tol)))
    p <- calcPrices(x, pre)
    rows <- rbind(rows, .eq_row("inverse_demand", abs(price - p) / pmax(1, abs(p)),
                               tol, product = x@labels[[2]]))
    dp <- ifelse(x@demand == "linear", x@slopes, x@slopes * p / total)
    # Evaluate plant primitives directly, independently of the solver.
    mc <- vapply(seq_len(nrow(q)), function(i) costs[[i]](q[i, ]), numeric(1))
    if (!pre) mc <- mc * (1 + x@mcDelta)
    retain <- if ("tariffPre" %in% methods::slotNames(x))
        1 - (if (pre) x@tariffPre else x@tariffPost) else matrix(1, nrow(q), ncol(q))
    grad <- sweep(retain, 2, p, "*") +
        sweep(crossprod(owner, retain * q), 2, dp, "*") - mc
    direction <- if (isFALSE(x@output)) -1 else 1
    if (methods::is(x, "Stackelberg")) {
        d2p <- ifelse(x@demand == "linear", 0, dp * (x@slopes - 1) / total)
        extra <- .eq_leader_gradient(x, pre, q, active, owner, cap, dp, d2p, tol, direction * grad)
        if (is.null(extra)) return(rbind(rows, .eq_row("quantity_kkt", status = "unavailable",
            message = "Cannot verify follower response at a kink, with shared capacity or ownership, or with a singular Jacobian.")))
        grad <- grad + extra
    }
    scale <- pmax(abs(grad + mc), abs(mc), 1)
    grad <- direction * grad
    # A binding plant has one nonnegative shadow price across its goods.
    # Unproduced goods may earn no more than that shadow price.
    shadow <- vapply(seq_len(nrow(q)), function(i) {
        if (gap[i] > tol) return(0)
        max(0, grad[i, active[i, ]])
    }, numeric(1))
    residual <- grad - shadow
    residual[q <= tol] <- pmax(0, residual[q <= tol])
    labels <- outer(x@labels[[1]], x@labels[[2]], paste, sep = "/")
    rbind(rows, .eq_row("quantity_kkt", abs(residual[active]) / scale[active],
                       tol, product = labels[active]))
}
