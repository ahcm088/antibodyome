#' Compare within-panel log-intensity profiles across groups
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @inheritParams permutation_budget
#' @inheritParams test_panels
#' @param metric Use both prespecified quadratic forms (default), only
#'   equal probe weights (`"euclidean"`), or only the regularized inverse
#'   covariance (`"ridge"`).
#' @details Supply complete log intensities in comparable units. For each
#'   panel subtract its mean separately in every serum. Any additive
#'   shift shared by all matched probes in a serum cancels, even if the
#'   shift depends on group. Analyse the resulting relative measurements
#'   within exchangeability blocks. Repeated symbols retain all probes.
#'   This analysis does not use binary reactivity, fractional ranks or
#'   outside-count matching. Transformations before input can change the
#'   hypothesis, especially nonlinear normalization.
#'
#'   Under the null, given relative profiles and case counts within blocks,
#'   label allocations are uniform within blocks. Equal mean profiles alone
#'   are insufficient. Unequal residual distributions, technical artifacts
#'   or dependent sera can invalidate a mean-only interpretation. This is
#'   a panel-level comparison. A rejection identifies neither a specific
#'   antigen nor a mechanism.
#'
#'   Let Z be the relative measurements centred by column within each
#'   mixed block and v the block-centred labels. With U = Z'v, the
#'   Euclidean statistic is the sum of squared entries of U. The ridge
#'   statistic is U'W^(-1)U. For p matched probes, S = Z'Z divided by
#'   the number of sera in mixed blocks minus the number of mixed blocks.
#'   W is the average of S and an identity matrix scaled by trace(S)/(p-1).
#'   The covariance uses no allocation information beyond block margins.
#'   Both metrics use the same allocations. A constant profile within each
#'   block yields p = 1. Comparisons include ties within relative tolerance
#'   1e-10. Holm adjustment covers every requested panel and metric.
#'   Plan multiplicity separately for claims selected across analyses.
#'
#' @return A list containing:
#' * `results`, one row per set and metric, with statistic, inclusive
#'   tail count, raw p-value, Holm adjustment and rejection indicator.
#'   Exact p-values count the observed allocation once. Monte Carlo uses
#'   (1 + tail_count)/(1 + B) and simultaneous bounds as in
#'   [permutation_diagnostics()]. Missing comparisons stay at p = 1.
#' * `panels`, coverage, overlap, effective covariance rank, average of
#'   the block-weighted probe contrasts and root mean squared deviation
#'   from that average. These effect summaries are descriptive. Fewer
#'   than two matched probes or no mixed blocks prevent comparison.
#' * `probes`, signed case-minus-control log contrasts and deviations
#'   from the panel average. Block weights are cases times controls
#'   divided by block size. Use `plot(result, set = "name")` to inspect
#'   these estimates with ggplot2.
#' * `blocks`, group counts and weights, and `method` and `seed`.
#' @references
#' Winkler et al. (2014), \doi{10.1016/j.neuroimage.2014.01.060}.
#' Li et al. (2020), \doi{10.1214/19-AOS1869}.
#' @examples
#' x <- simulate_antibodyome(n = 12, p = 24, effect = 1)
#' sets <- list(first = paste0("P", 1:6), all = paste0("P", 1:24))
#' fit <- profile_test(x, sets, "group", "batch", method = "exact")
#' fit$panels
#' fit$results
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit, set = "first")
#' @export
profile_test <- function(x, sets, group, strata = NULL,
                         metric = c("both", "euclidean", "ridge"),
                         method = c("monte_carlo", "exact"),
                         B = 9999L, seed = 1L, alpha = .05, conf.level = .95,
                         max_allocations = 100000L) {
    validate_data(x)
    Y <- x$intensities
    if (x$scale != "log" || anyNA(Y)) stop("Supply complete log-scale measurements.")
    metric <- match.arg(metric)
    metrics <- if (metric == "both") c("euclidean", "ridge") else metric
    method <- match.arg(method)
    exact <- method == "exact"
    check_probability(alpha, "alpha")
    g <- inspection_group(x, group)
    strata <- if (is.null(strata)) rep("all", nrow(Y)) else metadata_value(x, strata)
    if (anyNA(strata)) stop("Missing block assignments.")
    if (is.null(sets)) stop("Supply a named list of sets.")
    coverage <- panel_coverage(x$annotation$symbol, sets)
    block <- match(strata, unique(strata))
    size <- tabulate(block)
    cases <- tabulate(block[g == 1], nbins = length(size))
    controls <- size - cases
    w <- as.numeric(cases) * controls / size
    keep <- which(w[block] > 0)
    blocks <- data.frame(stratum = as.character(unique(strata)), cases = cases,
                         controls = controls, weight = w, row.names = NULL)
    b <- match(block[keep], unique(block[keep]))
    fractions <- (cases / size)[block[keep]]
    v <- g[keep] - fractions
    whole <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z) &&
        z >= 0 && z <= .Machine$integer.max && z == floor(z)
    supported <- length(keep) > 0L & coverage$probes >= 2L
    if (exact) {
        if (!missing(B) || !missing(seed) || !missing(conf.level))
            stop("Omit B, seed and conf.level for exact enumeration.")
        if (!whole(max_allocations) || max_allocations < 1L) stop("Invalid max_allocations.")
        N <- prod(round(choose(size, cases)))
        if (any(supported) && (!is.finite(N) || N > max_allocations))
            stop("The full design exceeds max_allocations.")
        seed <- NULL
    } else {
        if (!missing(max_allocations)) stop("max_allocations requires exact enumeration.")
        if (!whole(B) || B < 1 || !whole(seed)) stop("Invalid B or seed.")
        check_probability(conf.level, "conf.level")
        N <- as.numeric(B)
        if (1/(N+1) > alpha/(length(metrics)*length(sets)))
            warning("The first Holm cutoff is unreachable with this budget.")
        old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
        on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
                else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
                    rm(".Random.seed", envir = globalenv()))
        set.seed(seed)
    }
    models <- lapply(seq_along(sets), function(i) {
        cols <- which(x$annotation$symbol %in% sets[[i]])
        profile_model(Y[keep, cols, drop = FALSE], b, v, sum(w), metrics,
                      coverage[i, ], x$annotation$symbol[cols])
    })
    if (any(supported)) {
        groups <- split(seq_along(b), b)
        plan <- lapply(groups, function(ix) {
            n <- length(ix)
            a <- sum(g[keep[ix]])
            k <- min(a, n-a)
            choices <- if (exact) {
                if (k == 1L) matrix(seq_len(n), 1L) else utils::combn(n, k)
            }
            list(ix = ix, n = n, k = k, select = choices, complement = a > k)
        })
        width <- min(512L, max(1L, floor(1e6 / length(keep))))
        for (start in seq(1, N, by = width)) {
            ids <- start:min(N, start + width - 1)
            V <- profile_labels(plan, ids, fractions, exact)
            for (i in which(supported)) {
                fit <- models[[i]]
                if (is.null(fit$basis)) next
                q <- profile_stat(fit$basis, V)
                cutoff <- fit$results$statistic * (1 - 1e-10)
                models[[i]]$results$tail_count <- fit$results$tail_count + rowSums(q >= cutoff)
            }
        }
    }
    bind <- function(key) do.call(rbind, lapply(models, "[[", key))
    results <- bind("results")
    available <- !is.na(results$statistic)
    constant <- results$status == "constant_profile"
    results$tail_count[constant] <- N
    results$allocations <- ifelse(available, N, NA_real_)
    if (exact && any(results$tail_count[available] < 1L))
        stop("Exact enumeration failed to reproduce the observed statistic.")
    results$p <- ifelse(available, (results$tail_count + !exact)/(N + !exact), 1)
    results$holm <- stats::p.adjust(results$p, "holm")
    results$alpha <- alpha
    results$reject <- results$holm <= alpha
    if (exact) {
        results$precision <- ifelse(available, "exact", "unsupported")
    } else {
        hits <- ifelse(available, results$tail_count, N)
        results$conf.level <- conf.level
        results <- cbind(results, permutation_limits(hits, rep(N, nrow(results)),
                                                     available, alpha, conf.level))
    }
    structure(list(results = results, panels = bind("panels"), probes = bind("probes"),
                   blocks = blocks, method = method, seed = seed), class = "antibodyome_profile")
}

profile_labels <- function(plan, ids, fractions, exact) {
    m <- length(ids)
    code <- ids - 1
    V <- matrix(0, length(fractions), m)
    for (z in plan) {
        if (exact) {
            base <- ncol(z$select)
            selected <- z$select[, code %% base + 1, drop = FALSE]
            code <- code %/% base
        } else {
            selected <- vapply(seq_len(m), function(j) sample.int(z$n, z$k),
                               integer(z$k))
        }
        if (z$complement) V[z$ix, ] <- 1
        V[cbind(z$ix[selected], rep(seq_len(m), each = z$k))] <- as.integer(!z$complement)
    }
    V - fractions
}

profile_model <- function(X, b, v, weight, metrics, coverage, symbols) {
    p <- ncol(X)
    n <- nrow(X)
    status <- if (p < 2L) "too_few_probes" else if (n == 0L) "no_overlap" else "available"
    key <- coverage$set
    basis <- NULL
    statistic <- rep(NA_real_, length(metrics))
    delta <- deviation <- rep(NA_real_, p)
    level <- rms <- rank <- NA_real_
    if (status == "available") {
        # Subtract references before centring to avoid cancellation from
        # large block baselines or additive shifts shared by a serum.
        X0 <- X - X[match(b, b), , drop = FALSE]
        delta <- as.numeric(crossprod(X0, v)) / weight
        level <- mean(delta)
        Z <- X0 - X0[,1L]
        Z <- Z - rowMeans(Z)
        Z <- Z - (rowsum(Z, b, reorder = FALSE) / tabulate(b))[b, , drop = FALSE]
        if (!all(is.finite(Z)) || !all(is.finite(delta))) stop("Non-finite profile contrast.")
        if (max(abs(Z)) <= 32 * .Machine$double.eps * max(abs(X))) {
            status <- "constant_profile"
            deviation[] <- 0
            rank <- 0L
            statistic[] <- 0
        } else {
            deviation <- as.numeric(crossprod(Z, v)) / weight
            # Work in the smaller singular-vector space even when p > n.
            f <- svd(Z, nv = 0)
            rank <- sum(f$d > max(n,p) * .Machine$double.eps * f$d[1])
            variance <- f$d^2 / (n - max(b))
            target <- sum(variance)/(p-1)
            if (!is.finite(target) || target <= 0) stop("Rescale the log measurements.")
            factors <- rbind(euclidean = f$d^2, ridge = 2*f$d^2/(variance + target))
            basis <- list(U = f$u, factors = factors[metrics, , drop = FALSE])
            statistic <- as.numeric(profile_stat(basis, v))
            if (any(!is.finite(statistic))) stop("Non-finite profile statistic.")
        }
        rms <- sqrt(mean(deviation^2))
    }
    list(basis = basis,
         panels = data.frame(coverage, n_overlap = n, weight = weight, status = status,
                             covariance_rank = rank, mean_delta = level, rms_deviation = rms,
                             row.names = NULL),
         probes = data.frame(set = rep(key, p), probe_id = as.character(colnames(X)), symbol = symbols,
                             delta = delta, deviation = deviation, row.names = NULL),
         results = data.frame(set = key, metric = metrics, status = status,
                              statistic = statistic, tail_count = ifelse(is.na(statistic), NA_real_, 0)))
}

profile_stat <- function(basis, V) {
    q <- basis$factors %*% (crossprod(basis$U, V)^2)
    # Bound numerical residuals when the theoretical contrast is zero.
    tol <- (64 * .Machine$double.eps)^2 * nrow(basis$U) * rowSums(basis$factors)
    q[q <= tol] <- 0
    q
}

#' @export
print.antibodyome_profile <- function(x, ...) {
    cat("Within-panel log profiles (", x$method, ")\n", sep = "")
    print(x$results[c("set","metric","status","p","holm","reject","precision")],
          row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_profile <- function(x, set = NULL, ...) {
    check_plotting()
    if (is.null(set) && nrow(x$panels) == 1L) set <- x$panels$set
    if (!is.character(set) || length(set) != 1L || !set %in% x$panels$set)
        stop("Specify one panel name with set.")
    d <- x$probes[x$probes$set == set, ]
    level <- x$panels$mean_delta[x$panels$set == set]
    if (!is.finite(level)) stop("Unavailable panel.")
    d$id <- factor(d$probe_id, levels = rev(d$probe_id))
    ggplot2::ggplot(d, ggplot2::aes(.data$delta, .data$id)) +
        ggplot2::geom_vline(xintercept = level, linetype = 2, colour = "#405666") +
        ggplot2::geom_segment(ggplot2::aes(yend = .data$id), xend = level,
                              linewidth = .8, colour = "#839FAB") +
        ggplot2::geom_point(colour = "#166D74", size = 2.6) +
        ggplot2::labs(title = set, x = "Case minus control log intensity", y = NULL,
                      subtitle = "Dashed line shows the panel mean contrast") +
        repertoire_theme()
}
