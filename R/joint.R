# Common marginal allocations. Retain only mixed blocks for scoring, but
# preprocess the complete cohort first. Store labels once as bytes.
joint_draws <- function(g, block, exact, B, cap) {
    groups <- split(seq_along(g), block)
    plan <- lapply(groups, function(ix) {
        n <- length(ix)
        a <- sum(g[ix])
        k <- min(a, n - a)
        list(ix = ix, n = n, k = k, complement = a > k)
    })
    if (exact) {
        B <- prod(vapply(plan, function(z) round(choose(z$n, z$k)), numeric(1)))
        if (!is.finite(B) || B > cap) stop("The full design exceeds max_allocations.")
        for (i in seq_along(plan)) {
            z <- plan[[i]]
            plan[[i]]$select <- if (z$k == 1L) matrix(seq_len(z$n), 1L) else
                utils::combn(z$n, z$k)
        }
    }
    n <- length(g)
    labels <- matrix(as.raw(0), n, B + 1)
    labels[, 1L] <- as.raw(g)
    width <- max(1, min(512, floor(1e6 / n)))
    for (start in seq(1, B, by = width)) {
        ids <- start:min(B, start + width - 1)
        # Zero fractions request raw labels from the shared block sampler.
        labels[, ids + 1] <- as.raw(profile_labels(plan, ids, numeric(n), exact))
    }
    labels
}

# Reduced case fractions yield a common integer denominator. Do not
# silently change the order of adjacent scores outside the exact range.
joint_weights <- function(g, block) {
    gcd <- function(a, b) {
        while (b > 0) {
            r <- a %% b
            a <- b
            b <- r
        }
        a
    }
    size <- tabulate(block)
    cases <- tabulate(block[g == 1], nbins = length(size))
    divisor <- mapply(gcd, cases, size)
    den <- size / divisor
    D <- 1
    for (v in unique(den)) {
        D <- D / gcd(D, v) * v
        if (D >= 2^51) stop("Block fractions exceed safe integer precision.")
    }
    list(D = D, w = ((D / den) * (cases / divisor))[block])
}

# X contains binary calls or twice the midranks. Removing a common
# additive constant from SKAT avoids squaring the common denominator.
joint_order <- function(X, labels, weights) {
    D <- weights$D
    if (D * sum(X) >= 2^51) stop("Panel exceeds safe integer precision.")
    total <- drop(crossprod(weights$w, X))
    center <- round(total / D)
    rem <- total - center * D
    out <- matrix(0, ncol(labels), 2L)
    width <- max(1, min(4096, floor(1e6 / max(dim(X)))))
    for (start in seq(1, ncol(labels), by = width)) {
        ids <- start:min(ncol(labels), start + width - 1)
        G <- matrix(as.numeric(labels[, ids, drop = FALSE]), nrow(X))
        q <- crossprod(X, G) - center
        terms <- q * (D * q - 2 * rem)
        if (any(colSums(abs(terms)) >= 2^52))
            stop("SKAT exceeds safe integer precision.")
        out[ids, 1L] <- abs(D * colSums(q) - sum(rem))
        out[ids, 2L] <- colSums(terms)
    }
    out
}

# Row 1 is the observed label vector. In enumeration it also occurs in
# the complete table, so remove the leading copy only in that mode.
joint_union <- function(stat, exact) {
    observed <- stat[1L, ]
    if (exact) stat <- stat[-1L, , drop = FALSE]
    tail <- colSums(sweep(stat, 2L, observed, ">="))
    if (any(tail < 1)) stop("Observed scores missing from the allocation table.")
    m <- min(tail)
    M <- nrow(stat)
    w <- if (exact) 0 else ceiling(sqrt(2 * m * log(M)))
    keep <- rep(FALSE, M)
    for (j in seq_len(4L)) {
        z <- stat[, j]
        cut <- -sort(-z, partial = m)[m]
        include <- sum(z >= cut) <= m + w
        keep <- keep | z > cut | (include & z == cut)
    }
    c(unname(tail), min(4 * m, sum(keep)))
}

# Bound the enumerated A4 probability via its four marginal tail
# probabilities. The selected union count itself is not binomial.
joint_limits <- function(counts, available, B, alpha, conf.level) {
    n <- nrow(counts)
    bounds <- permutation_limits(as.vector(counts) - 1, rep(B, 4 * n),
                                 rep(TRUE, 4 * n), alpha, conf.level)
    lo <- apply(matrix(bounds$lower, n), 1L, min)
    hi <- pmin(1, 4 * apply(matrix(bounds$upper, n), 1L, min))
    lo[!available] <- hi[!available] <- 1
    low <- stats::p.adjust(lo, "holm")
    high <- stats::p.adjust(hi, "holm")
    precision <- ifelse(high <= alpha, "below_or_at_alpha",
                        ifelse(low > alpha, "above_alpha", "unresolved"))
    data.frame(lower = lo, upper = hi, holm_lower = low, holm_upper = high,
               precision = precision)
}

#' Experimental joint test of a prespecified panel family
#'
#' Test each panel once using burden and SKAT for both binary calls and
#' fractional ranks. Choose this family before examining group differences.
#' For inferences about individual components, see [test_panels()].
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @inheritParams permutation_budget
#' @param method Use `"exact"` (default) to enumerate the blocked allocations
#'   or `"monte_carlo"` to draw a fixed number of random allocations.
#'   Omit B, seed and conf.level for enumeration.
#' @param max_allocations Limit on the number of enumerated allocations.
#'   Exceeding the limit stops the analysis. Omit in Monte Carlo mode.
#'
#' @details
#' Supply complete log-scale data from one cohort. The null for each panel
#' requires joint exchangeability of its two representations within blocks
#' conditional on the group counts. Both use the full cohort, including
#' sera from single-group blocks, for preprocessing. Only mixed blocks
#' contribute to the scores. Calls use the fixed threshold 3. Ranks use
#' median-centred intensities. See [blocked_test()] and [panel_support()].
#' Outside conditioning is unavailable because all four components share
#' the same marginal allocation space. Panel overlap is allowed.
#'
#' In each component, the inclusive upper rank R counts scores at least
#' as large as the score of a given allocation. Let m be the smallest
#' observed R. Exact A4 counts allocations with R at most m in any
#' component, then divides by the number of allocations.
#'
#' Monte Carlo T4 uses B independent uniform draws with replacement and
#' the observed allocation once more as the first row, so M = B + 1.
#' Each component may include the entire tie group crossing position m
#' if its last position is at most m + ceiling(sqrt(2*m*log(M))).
#' Divide the smaller of the expanded union count and 4*m by M.
#' This can only increase the unexpanded panel p-value on those draws.
#' Holm adjustment is across all prespecified panels, including panels
#' without support at p = 1. The test cannot identify a specific component.
#' Choosing between this test and the fixed component family by significance
#' would require further correction.
#'
#' The Monte Carlo bounds target the exact A4 p-value conditional on the
#' data. Simultaneous Clopper-Pearson bounds for the four marginal tails
#' per panel use only the B random draws and Bonferroni across all tails.
#' The panel lower limit is the smallest lower endpoint and the upper
#' limit is four times the smallest upper endpoint, capped at one.
#' Applying Holm to each endpoint vector gives simultaneous adjusted
#' bounds. These conservative bounds can stay wide even for large B.
#' An unresolved result can disagree with exact enumeration. Do not
#' repeat draws until a preferred decision or precision is obtained.
#' The default Monte Carlo budget is a research setting. It cannot
#' guarantee precision.
#'
#' Memory use includes one byte per mixed serum per allocation plus
#' working space for the current panel. The algorithm stops when the
#' integer representation of scores cannot safely preserve ties.
#'
#' @section Experimental status:
#' The label means two things: the arguments and the returned structure may
#' change without a deprecation cycle, and a result should not carry a
#' published claim on its own. It does not mean the counts are wrong. Under
#' enumeration they were checked against an independent reference on 300
#' matrices with every count matching, and the algebraic identity behind the
#' scores was rebuilt by hand over all 7,776 allocations of a small design
#' with a worst absolute difference of zero.
#'
#' The two methods do not carry the same evidence, which is why they are
#' listed separately in the criterion for retiring the label. Enumeration
#' gives an exact p-value and does not use the tie expansion at all. The
#' Monte Carlo path is where the open questions are: at the budgets used so
#' far it has rejected without being able to certify the rejection. With
#' 1,999 draws, 421 of 2,400 decisions were unresolved, including every one
#' of the 193 rejections. Plan the budget with [permutation_budget()] before
#' the run, and read `zero_hit_B`: below that floor no rejection can be
#' certified, whatever the data.
#'
#' The conditions that would retire the label, with their thresholds, are
#' fixed in `logs/antibodyome_criterio_experimental.md` of the research
#' monorepo, which is private while the thesis is unpublished. They were
#' written before the measurements exist, so that removing the label is the
#' outcome of a measurement rather than a change of mind.
#' @return An `antibodyome_joint` object with the following components.
#' * `results`, one row per set. `p` and `holm` are raw and adjusted panel
#'   p-values. `reject` uses the specified method and alpha.
#'   `allocations` includes the observation, and `tail_count` is the final
#'   numerator including the T4 cap where applicable. Both are missing
#'   when no computation was needed. `status` indicates available support,
#'   no probes, no overlap or no variation in either representation.
#'   In Monte Carlo mode `lower`, `upper`, `holm_lower`, and `holm_upper`
#'   bound the enumerated result. `precision` classifies adjusted bounds
#'   as below or at alpha, above alpha, or unresolved. It also identifies
#'   unsupported panels, known constants in Monte Carlo mode and exact tests.
#' * `support`, diagnostics from [panel_support()] for calls and ranks.
#' * `method`, `B` and `seed`. The latter two are NULL for enumeration.
#' @examples
#' x <- simulate_antibodyome(n = 12, p = 20, seed = 41)
#' s <- list(first = paste0("P", 1:4), second = c("P4", "P5"))
#' g <- rep(0:1, 6)
#' b <- rep(1:3, each = 4)
#' test_panels_joint(x, s, g, b)
#' mc <- test_panels_joint(x, s, g, b, method = "monte_carlo", B = 1999)
#' mc$results[c("set", "holm", "reject", "holm_lower", "holm_upper", "precision")]
#' @export
test_panels_joint <- function(x, sets, group, strata = NULL,
                              method = c("exact", "monte_carlo"),
                              B = 39999L, seed = 1L, max_allocations = 100000L,
                              alpha = .05, conf.level = .95) {
    method <- match.arg(method)
    exact <- method == "exact"
    check_probability(alpha, "alpha")
    whole <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z) &&
        z >= 0 && z < .Machine$integer.max && z == floor(z)
    if (exact) {
        if (!missing(B) || !missing(seed) || !missing(conf.level))
            stop("Omit B, seed and conf.level for exact enumeration.")
        if (!whole(max_allocations) || max_allocations < 1)
            stop("Invalid max_allocations.")
        seed <- NULL
    } else {
        if (!missing(max_allocations)) stop("max_allocations requires exact enumeration.")
        if (!whole(B) || B < 1 || !whole(seed)) stop("Invalid B or seed.")
        B <- as.numeric(B)
        check_probability(conf.level, "conf.level")
        if (1/(B + 1) > alpha/length(sets))
            warning("The first Holm cutoff is unreachable with this budget.")
    }
    support <- list(calls = panel_support(x, sets, group, strata, measure = "calls"),
                    ranks = panel_support(x, sets, group, strata, measure = "ranks"))
    info <- support$calls$panels
    unsupported <- info$n_probes == 0 | info$n_overlap == 0
    constant <- !unsupported & info$n_varying == 0 & support$ranks$panels$n_varying == 0
    available <- !unsupported & !constant
    M <- if (exact) 1 else B + 1
    if (any(available)) {
        Y <- x$intensities
        g <- inspection_group(x, group)
        s <- if (is.null(strata)) rep(1L, length(g)) else metadata_value(x, strata)
        block <- match(s, unique(s))
        mixed <- info$n_overlap[1L]
        a <- tabulate(block[g == 1], nbins = max(block))
        use <- (a > 0 & a < tabulate(block))[block]
        stopifnot(sum(use) == mixed)
        g <- g[use]
        block <- match(block[use], unique(block[use]))
        weights <- joint_weights(g, block)
        if (!exact) {
            old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
            on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
                    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
                        rm(".Random.seed", envir = globalenv()))
            set.seed(seed, sample.kind = "Rejection")
        }
        labels <- joint_draws(g, block, exact, B, max_allocations)
        M <- ncol(labels) - as.integer(exact)
        calls <- blocked_measurements(Y, "calls", 3)[use, , drop = FALSE] * 1
        ranks <- round(2 * nrow(Y) * blocked_measurements(Y, "ranks", 3)[use, , drop = FALSE])
    }
    counts <- matrix(as.numeric(M), length(sets), 5L)
    for (i in which(available)) {
        ix <- x$annotation$symbol %in% sets[[i]]
        sc <- cbind(joint_order(calls[, ix, drop = FALSE], labels, weights),
                    joint_order(ranks[, ix, drop = FALSE], labels, weights))
        counts[i, ] <- joint_union(sc, exact)
    }
    p <- counts[, 5L] / M
    adjusted <- stats::p.adjust(p, "holm")
    status <- ifelse(available, "available", ifelse(constant, "no_variation", info$status))
    out <- data.frame(set = info$set, n_probes = info$n_probes, n_overlap = info$n_overlap,
                      status = status, allocations = ifelse(available, M, NA_real_),
                      tail_count = ifelse(available, counts[, 5L], NA_real_),
                      p = p, holm = adjusted, alpha = alpha, reject = adjusted <= alpha)
    if (exact) {
        out$precision <- "exact"
    } else {
        out$conf.level <- conf.level
        out <- cbind(out, joint_limits(counts[, 1:4, drop = FALSE], available, B, alpha, conf.level))
        out$precision[constant] <- "constant"
    }
    out$precision[unsupported] <- "unsupported"
    structure(list(results = out, support = support, method = method,
                   B = if (!exact) B, seed = seed), class = "antibodyome_joint")
}

#' @export
print.antibodyome_joint <- function(x, ...) {
    d <- x$results
    cat("Experimental joint panel test with Holm adjustment\n")
    if (x$method == "exact") {
        cat("A4, exact enumeration\n")
    } else {
        cat("T4,", x$B, "shared random allocations plus the observed one\n")
        cat("Precision bounds target enumerated A4. Unresolved:",
            sum(d$precision == "unresolved"), "\n")
    }
    print(d[c("set", "status", "p", "holm", "reject", "precision")], row.names = FALSE)
    invisible(x)
}
