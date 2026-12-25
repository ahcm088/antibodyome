#' Do the Antigen Sets Move Together?
#'
#' Measures how strongly the per-set reactivity counts correlate with one
#' another relative to independently permuted serum orders within sets.
#' This is an exploratory diagnostic of residual association.
#'
#' @param object An `antibodyome_reactivity` object from [call_reactivity()],
#'   or a 0/1 matrix of reactivity calls, samples x antigens.
#' @param sets A named list of character vectors of antigen symbols, such as
#'   [disjoint_partition()] returns. At least three.
#' @param reference Which sera to compute the correlations on: logical,
#'   index or name. Default `NULL` uses the controls when `object` knows them
#'   and every serum otherwise. See Details.
#' @param symbols Character vector naming the antigen of each column, in
#'   column order. Default `NULL` uses the column names.
#' @param adjust Regress each count on the logarithm of one plus the
#'   count outside the set before correlating. Default TRUE.
#' @param null Which null to compare against. `"sera"`, the default,
#'   permutes the sera within each set's count independently, breaking the
#'   coupling between sets and nothing else. `"annotation"` reshuffles the
#'   antigens between sets at fixed set sizes; it is kept only to reproduce
#'   older analyses and warns, because it redistributes coordination instead
#'   of destroying it.
#' @param n_null Integer. Draws of the null. Default 200.
#' @param seed Integer. Seeds the permutation, so a rerun reproduces.
#' @param gate Numeric. The ratio at or above which a latent model is
#'   considered worth fitting. Default 1.5, the value fixed in advance for
#'   the analysis this package comes from.
#'
#' @details
#' The statistic is the mean of \eqn{|r|} over all pairs of sets, taken on the
#' matrix of per-serum, per-set counts. Sets whose count does not vary among
#' the reference sera are dropped, since a constant has no correlation.
#'
#' The default null permutes the residuals independently by set. A ratio
#' above the chosen threshold motivates an examination of loadings, fit
#' and stability. Neither the ratio nor its permutation tail area tests
#' unidimensionality. Small reference samples can obscure structure.
#'
#' @return An object of class `antibodyome_coordination`: a list with
#'   `observed`, `null_median`, `ratio`, `p_value`, `passes_gate`, the `gate`
#'   used, the `null` draws, and the counts of sets and sera the statistic
#'   rests on.
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(60 * 90), 60, 90,
#'             dimnames = list(NULL, paste0("ag", 1:90)))
#' shared <- rnorm(60) * 2                    # one axis across three sets
#' Y[, 1:30] <- Y[, 1:30] + shared
#' r <- call_reactivity(Y, controls = 31:60)
#' sets <- split(paste0("ag", 1:90), rep(1:9, each = 10))
#' coordination(r, sets, n_null = 50)
#'
#' @seealso [disjoint_partition()], [blocked_test()]
#' @export
coordination <- function(object, sets, reference = NULL, symbols = NULL,
                         adjust = TRUE, null = c("sera", "annotation"),
                         n_null = 200L, seed = 1L, gate = 1.5) {
    null <- match.arg(null)
    if (null == "annotation")
        warning("null = \"annotation\" redistributes coordination between ",
                "sets instead of destroying it, so the ratio falls as ",
                "coordination rises and the gate cannot open. It is kept ",
                "only to reproduce earlier analyses.", call. = FALSE)
    if (!is.logical(adjust) || length(adjust) != 1L || is.na(adjust))
        stop("`adjust` must be TRUE or FALSE.")
    Z <- resolve_calls(object, "count")$calls
    symbols <- resolve_symbols(symbols, Z)
    if (!is.list(sets) || length(sets) < 3L)
        stop("`sets` must be a list of at least three sets; a correlation ",
             "between fewer than three has nothing to average.")
    if (is.null(names(sets)) || anyDuplicated(names(sets)))
        stop("`sets` must have unique names.")
    n_null <- as.integer(n_null)
    if (is.na(n_null) || n_null < 1L) stop("`n_null` must be >= 1.")
    if (!is.numeric(gate) || length(gate) != 1L || is.na(gate))
        stop("`gate` must be a single number.")

    # the vocabulary is checked before the sera, so that a mismatch between
    # `symbols` and the set members is reported before anything else
    present <- lapply(sets, function(s) which(symbols %in% s))
    if (sum(lengths(present) > 0L) < 3L)
        stop("fewer than three sets have any antigen on the array; are ",
             "`symbols` and the set members the same vocabulary?")

    if (is.null(reference)) {
        ctl <- if (inherits(object, "antibodyome_reactivity"))
            object$is_control else NULL
        rows <- if (!is.null(ctl) && any(ctl)) which(ctl) else seq_len(nrow(Z))
        if (is.null(ctl))
            message("no controls recorded on `object`; using every serum. ",
                    "Pass `reference` to restrict them.")
    } else {
        rows <- resolve_rows(reference, Z)
    }
    if (length(rows) < 5L)
        stop("need at least 5 sera to estimate correlations; got ",
             length(rows))
    Zr <- Z[rows, , drop = FALSE]

    # The nuisance is the reactivity count OUTSIDE each set, as in
    # kernel_test(). Adjusting on the whole-array total instead would be a
    # mistake with a measurable cost: a set's count is part of that total, so
    # removing it forces the residuals to sum near a constant and makes them
    # negatively correlated by construction. On an array with nothing shared
    # that inflates the ratio to 2.13, opening the gate on noise.
    total <- rowSums(Zr)
    drop_outside <- if (adjust) function(M) {
        for (j in seq_len(ncol(M))) {
            h <- qr(cbind(1, log(pmax(total - M[, j], 0) + 1)))
            M[, j] <- qr.resid(h, M[, j, drop = FALSE])
        }
        M
    } else identity

    obs <- mean_abs_cor(drop_outside(count_matrix(Zr, present)))
    if (is.na(obs))
        stop("fewer than three sets have a count that varies among the ",
             "reference sera, so there is nothing to correlate.")

    set.seed(as.integer(seed))
    draws <- if (null == "sera") {
        # break the alignment between sets, keep each set's own distribution
        X <- drop_outside(count_matrix(Zr, present))
        vapply(seq_len(n_null),
               function(b) mean_abs_cor(apply(X, 2, sample)), numeric(1))
    } else {
        # the pool must stay in step with the sizes it is dealt back into, so
        # it is the flat concatenation of the sets, duplicates and all
        pool <- unlist(sets, use.names = FALSE)
        deal <- rep(seq_along(sets), lengths(sets))
        vapply(seq_len(n_null), function(b) {
            idx <- lapply(split(sample(pool), deal),
                          function(s) which(symbols %in% s))
            mean_abs_cor(drop_outside(count_matrix(Zr, idx)))
        }, numeric(1))
    }
    med <- stats::median(draws, na.rm = TRUE)
    ratio <- obs / med
    structure(list(observed = obs, null_median = med, ratio = ratio,
                   p_value = (1 + sum(draws >= obs, na.rm = TRUE)) /
                       (1 + n_null),
                   passes_gate = !is.na(ratio) && ratio >= gate,
                   gate = gate, null = draws, null_type = null,
                   adjusted = adjust, n_sets = length(sets),
                   n_sera = length(rows), n_null = n_null),
              class = "antibodyome_coordination")
}

#' @export
print.antibodyome_coordination <- function(x, ...) {
    cat(sprintf("<antibodyome coordination> %d sets over %d reference sera\n",
                x$n_sets, x$n_sera))
    cat(sprintf("  mean |r| between set counts%s: %.4f\n",
                if (isTRUE(x$adjusted)) ", outside count adjusted" else
                    " (NOT adjusted for total reactivity)", x$observed))
    cat(sprintf("  %s, %d draws: %.4f\n",
                if (identical(x$null_type, "annotation"))
                    "shuffled annotation" else "sera permuted within each set",
                x$n_null, x$null_median))
    cat(sprintf("  ratio %.2f (p = %.3f), gate %.1f\n", x$ratio, x$p_value,
                x$gate))
    if (identical(x$null_type, "annotation"))
        cat("  this null runs backwards; the ratio falls as coordination rises\n")
    else if (!isTRUE(x$adjusted))
        cat("  unadjusted counts can share variation in breadth\n")
    else cat(if (x$passes_gate)
        "  above heuristic threshold; inspect model fit and loadings\n" else
        "  below heuristic threshold; latent structure remains uncertain\n")
    invisible(x)
}


# people x sets counts. `present` holds column indices, already resolved, so
# the null draws do not re-match symbols more often than they must.
count_matrix <- function(Z, present) {
    m <- vapply(present, function(i) rowSums(Z[, i, drop = FALSE]),
                numeric(nrow(Z)))
    if (is.null(dim(m))) m <- matrix(m, nrow = nrow(Z))
    m
}

mean_abs_cor <- function(M) {
    keep <- apply(M, 2, stats::sd) > 0
    keep[is.na(keep)] <- FALSE
    if (sum(keep) < 3L) return(NA_real_)
    C <- abs(stats::cor(M[, keep, drop = FALSE]))
    mean(C[upper.tri(C)])
}
