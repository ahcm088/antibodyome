#' Label-blind antigen-set tests with a fixed permutation budget
#'
#' Analyse one cohort at a time. The reference for [call_reactivity()] is
#' the entire input cohort. This defines relative outliers within that
#' cohort. Common responses can be masked, particularly in case-rich data.
#'
#' @param Y Complete finite numeric matrix, sera by named probes, or a
#'   log-scale [antibodyome()] object. Preprocessing must be independent
#'   of group. Objects supply symbols from their probe annotation.
#' @param sets Named list of prespecified vectors of antigen symbols.
#' @param group Binary 0/1, logical, or two-level factor (second level positive).
#'   With an experiment, a metadata column name is also accepted.
#' @param strata Optional vector of exchangeability blocks, one per serum,
#'   or a metadata column name with an experiment.
#' @param symbols Optional antigen symbol for each column. Each matched
#'   probe contributes once, including repeated probes for a symbol.
#' @param condition Add exact outside-set count to the blocks if "outside".
#' @param threshold Threshold applied after robust serum centring.
#' @param measure Use binary "calls" or "ranks" of serum-median-centred
#'   intensities within each probe divided by sample size (average ties).
#'   Ranks quantify relative intensity. They require marginal blocks and
#'   do not use a threshold.
#' @param B Fixed number of permutations, chosen before seeing outcomes.
#' @param seed Nonnegative integer seed.
#' @details
#' Within each block the score for a probe is its cross-product with
#' block-centred group labels. Burden squares the sum of scores and SKAT
#' sums their squares. The latter is unsigned. Validity requires uniform
#' allocation of the observed number of cases within each block under the
#' null for the measured calls. This is a design assumption, including for
#' blocks defined by outside counts. Batch confounding can violate it.
#' The conditional comparison is descriptive when outside counts are
#' downstream of disease. Strata containing only one group contribute zero.
#' @return Data frame in input order. 'n_overlap' counts sera in mixed
#'   blocks. 'delta' is the difference in mean counts or summed fractional
#'   ranks weighted across mixed
#'   blocks by cases times controls divided by block size. Unavailable
#'   contrasts retain p = 1 and delta = NA. Holm correction includes both
#'   scores for all supplied sets. The minimum possible p is 1/(B+1).
#'   The family size and matched symbol key are used by [cohort_conjunction()].
#' @examples
#' set.seed(10)
#' y <- matrix(rnorm(800), 40, dimnames = list(NULL, letters[1:20]))
#' blocked_test(y, list(panel = letters[1:8]), rep(0:1, 20), B = 99)
#' @export
blocked_test <- function(Y, sets, group, strata = NULL, symbols = NULL,
                         condition = c("marginal", "outside"),
                         threshold = 3, B = 9999L, seed = 1L,
                         measure = c("calls", "ranks")) {
    if (inherits(Y, "antibodyome")) {
        validate_data(Y)
        if (Y$scale != "log") stop("Supply log-scale measurements for testing.")
        if (!is.null(symbols)) stop("Use annotate_antigens() to change symbols.")
        group <- metadata_value(Y, group)
        strata <- metadata_value(Y, strata)
        symbols <- Y$annotation$symbol
        Y <- Y$intensities
    }
    condition <- match.arg(condition)
    measure <- match.arg(measure)
    if (measure == "ranks" && (condition != "marginal" || !missing(threshold)))
        stop("Ranks require marginal blocks and no threshold.")
    if (!is.matrix(Y) || !is.numeric(Y) || !all(is.finite(Y)) ||
        !ncol(Y) || is.null(colnames(Y)))
        stop("Y must be a finite numeric matrix with named columns.")
    n <- nrow(Y)
    if (n < 3L) stop("At least three sera are required.")
    if (!(is.factor(group) || is.logical(group) || is.numeric(group)) ||
        !is.null(dim(group))) stop("Use a binary vector or two-level factor.")
    y <- resolve_group(group, n)
    if (length(unique(y)) != 2L) stop("Both groups must be observed.")
    if (is.null(strata)) strata <- rep(1L, n)
    if (!is.atomic(strata) || !is.null(dim(strata)) ||
        length(strata) != n || anyNA(strata)) stop("Invalid strata.")
    if (!is.list(sets) || !length(sets) || is.null(names(sets)) ||
        anyNA(names(sets)) || any(!nzchar(names(sets))) || anyDuplicated(names(sets)) ||
        !all(vapply(sets, function(x) is.character(x) && length(x) > 0 &&
                    !anyNA(x) && all(nzchar(x)), logical(1))))
        stop("Use uniquely named, nonempty sets of symbols.")
    whole <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) &&
        x >= 0 && x <= .Machine$integer.max && x == floor(x)
    if (!whole(B) || B < 1 || !whole(seed)) stop("Invalid B or seed.")
    if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))
        stop("Use a finite threshold.")
    symbols <- resolve_symbols(symbols, Y)
    if (anyNA(symbols) || any(!nzchar(symbols))) stop("Missing symbols.")
    calls <- blocked_measurements(Y, measure, threshold)
    total <- rowSums(calls)
    # Restore the caller's RNG, including when no random number was drawn yet.
    old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
            else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
                rm(".Random.seed", envir = globalenv()))
    set.seed(seed)
    rows <- lapply(sets, function(s) {
        A <- calls[, symbols %in% s, drop = FALSE]
        block <- match(strata, unique(strata))
        if (condition == "outside")
            block <- interaction(block, total - rowSums(A), drop = TRUE)
        block_scores(A, y, block, B)
    })
    # Length prefixes avoid collisions between symbols containing separators.
    keys <- vapply(sets, function(s) {
        z <- sort(enc2utf8(symbols[symbols %in% s]), method = "radix")
        if (!length(z)) return("")
        paste0(nchar(z, type = "bytes"), ":", z, collapse = "")
    }, character(1))
    out <- data.frame(set = names(sets), condition = condition, B = B,
                      family_size = length(sets), target_key = unname(keys),
                      measure = measure, threshold = if (measure=="calls") threshold else NA_real_,
                      do.call(rbind, rows), row.names = NULL)
    adj <- matrix(stats::p.adjust(c(out$p_burden, out$p_skat), "holm"), ncol = 2)
    out$holm_burden <- adj[, 1L]
    out$holm_skat <- adj[, 2L]
    out
}

blocked_measurements <- function(Y, measure, threshold) {
    n <- nrow(Y)
    if (measure == "calls")
        return(call_reactivity(Y, seq_len(n), threshold = threshold)$calls)
    centered <- Y - apply(Y, 1L, stats::median)
    apply(centered, 2L, rank, ties.method = "average") / n
}

block_scores <- function(A, y, block, B) {
    mu <- stats::ave(as.numeric(y), block, FUN = mean)
    ix <- which(mu > 0 & mu < 1)
    m <- length(ix)
    empty <- function() data.frame(n_probes = ncol(A), n_overlap = m, delta = NA_real_,
                                    p_burden = 1, p_skat = 1)
    if (!m || !ncol(A)) return(empty())
    ix <- ix[order(block[ix])]
    g <- match(block[ix], unique(block[ix]))
    v <- y[ix] - mu[ix]
    X <- A[ix, , drop = FALSE]
    score <- as.numeric(crossprod(X, v))
    qb <- sum(score)^2
    qs <- sum(score^2)
    cb <- cs <- 0
    # Random ranks within contiguous blocks. Distinct integer offsets keep
    # both the permutation columns and their constituent blocks separate.
    offsets <- (g - 1L) / max(g)
    width <- 1 / max(g)
    done <- 0
    while (done < B) {
        k <- min(500, B - done)
        key <- rep(seq_len(k), each = m) + offsets + stats::runif(m*k)*width
        idx <- (order(key, method = "radix") - 1L) %% m + 1L
        V <- crossprod(X, matrix(v[idx], m, k))
        cb <- cb + sum(colSums(V)^2 >= qb - 1e-10 * max(1, qb))
        cs <- cs + sum(colSums(V^2) >= qs - 1e-10 * max(1, qs))
        done <- done + k
    }
    data.frame(n_probes = ncol(A), n_overlap = m, delta = sum(score)/sum(v^2),
               p_burden = (1 + cb)/(1 + B), p_skat = (1 + cs)/(1 + B))
}
