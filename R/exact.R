# Enumerate uniform allocations given the observed case count in each
# mixed block. Enumerating the smaller group reduces the combination tables.
exact_panel <- function(A, b, cases, size, cap, panel, probes, score) {
    key <- sort(enc2utf8(probes$symbol), method = "radix")
    key <- if (length(key)) paste0(nchar(key, type = "bytes"), ":", key, collapse = "") else ""
    result <- function(N, hits, minimum) {
        data.frame(set = panel$set, condition = panel$condition, target_key = key,
                   measure = panel$measure, threshold = panel$threshold,
                   n_probes = panel$n_probes, n_overlap = panel$n_overlap,
                   delta = score$delta, allocations = N,
                   tail_burden = hits[1], tail_skat = hits[2],
                   p_burden = if (is.na(N)) 1 else hits[1]/N,
                   p_skat = if (is.na(N)) 1 else hits[2]/N,
                   min_burden = minimum[1], min_skat = minimum[2], row.names = NULL)
    }
    if (!panel$n_probes || !panel$n_overlap)
        return(result(NA_real_, rep(NA_real_, 2), rep(NA_real_, 2)))
    mixed <- which(cases > 0 & cases < size)
    totals <- round(choose(size[mixed], cases[mixed]))
    N <- prod(totals)
    if (!is.finite(N) || N > cap)
        stop("Panel ", panel$set, " exceeds max_allocations. ",
             "Use a larger limit or a prespecified Monte Carlo budget for the full family.")
    if (panel$n_varying == 0L) return(result(N, c(N, N), c(1, 1)))
    groups <- split(which(b %in% mixed), factor(b[b %in% mixed], levels = mixed))
    # Work within blocks and centre at the first serum for numerical stability.
    blocks <- lapply(seq_along(mixed), function(j) {
        ix <- groups[[j]]
        a <- cases[mixed[j]]
        n <- length(ix)
        k <- min(a, n - a)
        select <- if (k == 1L) matrix(seq_len(n), nrow = 1L) else utils::combn(n, k)
        X <- A[ix, , drop = FALSE]
        X <- sweep(X, 2, X[1, ], "-")
        list(X = X, select = select, sign = if (k == a) 1 else -1,
             centre = colSums(X) * (k / n))
    })
    observed <- c(score$burden, score$skat)
    cutoff <- function(q) q - 1e-10 * pmax(1, q)
    stat <- matrix(0, 2L, N)
    # Mixed-radix digits index the Cartesian product without materializing
    # an n-sera by N-allocations matrix.
    width <- max(1L, min(512L, floor(1e6 / ncol(A))))
    for (start in seq(1, N, by = width)) {
        ix <- start:min(N, start + width - 1)
        code <- ix - 1
        U <- matrix(0, length(ix), ncol(A))
        for (block in blocks) {
            base <- ncol(block$select)
            digits <- code %% base + 1
            code <- code %/% base
            sums <- matrix(0, length(ix), ncol(A))
            for (r in seq_len(nrow(block$select)))
                sums <- sums + block$X[block$select[r, digits], , drop = FALSE]
            U <- U + block$sign * sweep(sums, 2, block$centre, "-")
        }
        stat[, ix] <- rbind(rowSums(U)^2, rowSums(U^2))
    }
    hits <- rowSums(stat >= cutoff(observed))
    minimum <- rowSums(stat >= cutoff(apply(stat, 1L, max))) / N
    if (any(hits < 1) || any(hits/N < minimum))
        stop("Exact enumeration could not reproduce the observed tail.")
    result(N, hits, minimum)
}

exact_family <- function(tab) {
    tab$family_size <- nrow(tab)
    adj <- stats::p.adjust(c(tab$p_burden, tab$p_skat), method = "holm")
    tab$holm_burden <- adj[seq_len(nrow(tab))]
    tab$holm_skat <- adj[nrow(tab) + seq_len(nrow(tab))]
    tab
}

exact_decisions <- function(tests, alpha) {
    d <- do.call(rbind, unname(tests))
    p <- c(d$p_burden, d$p_skat)
    adjusted <- stats::p.adjust(p, "holm")
    minimum <- c(d$min_burden, d$min_skat)
    data.frame(set = d$set, measure = d$measure, condition = d$condition,
               score = rep(c("burden", "skat"), each = nrow(d)),
               n_probes = d$n_probes, n_overlap = d$n_overlap,
               delta = c(d$delta, rep(NA_real_, nrow(d))),
               delta_per_probe = c(d$delta/d$n_probes, rep(NA_real_, nrow(d))),
               tests = length(p), allocations = d$allocations,
               tail_count = c(d$tail_burden, d$tail_skat), min_p = minimum,
               reaches_first_cutoff = minimum <= alpha / length(p),
               p = p, holm = adjusted, alpha = alpha, reject = adjusted <= alpha,
               precision = ifelse(is.na(d$allocations), "unsupported", "exact"),
               row.names = NULL)
}
