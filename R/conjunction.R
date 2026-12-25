#' Test for association in both prespecified cohorts
#'
#' @param first,second Full results from [blocked_test()] on the same
#'   prespecified sets and condition. Use the same case coding, antigen
#'   definitions and threshold in both cohorts. The matched symbol multiset
#'   is checked, but assay equivalence still needs independent verification.
#' @details
#' A claim requires evidence in both cohorts for the same score. For the
#' union null at least one component null holds, so the maximum p-value
#' is conservative whenever each true-null p-value is valid. Holm covers
#' all set-by-score claims in this family under arbitrary dependence.
#' Agreement of burden signs is an additional filter on association claims,
#' not a test of directional replicability. SKAT need not identify the
#' same antigens in both cohorts. Never supply a selected subset of rows.
#' @return One row per set with raw conjunction p-values, Holm-adjusted
#'   p-values and a burden direction agreement flag.
#' @examples
#' set.seed(5)
#' x <- matrix(rnorm(800), 40, dimnames = list(NULL, letters[1:20]))
#' fit <- function(i) blocked_test(x[i, ], list(A = letters[1:8]),
#'                                rep(0:1, 10), B = 99)
#' cohort_conjunction(fit(1:20), fit(21:40))
#' @export
cohort_conjunction <- function(first, second) {
    check <- function(d) {
        cols <- c("set","condition","measure","threshold","family_size",
                  "target_key","n_probes","delta","p_burden","p_skat")
        if (!is.data.frame(d) || !nrow(d) || !all(cols %in% names(d)) ||
            anyNA(d$set) || anyDuplicated(d$set) || anyNA(d$condition) ||
            length(unique(d$condition)) != 1L)
            stop("Expected complete blocked_test results with unique sets.")
        if (anyNA(d$family_size) || any(d$family_size != nrow(d)))
            stop("Selected rows are not complete families of sets.")
        if (anyNA(d$target_key) || anyNA(d$measure) || length(unique(d$measure)) != 1L)
            stop("Missing target keys or inconsistent measures.")
        for (p in list(d$p_burden, d$p_skat))
            if (!is.numeric(p) || any(!is.finite(p) | p < 0 | p > 1))
                stop("Invalid p-values.")
    }
    check(first)
    check(second)
    if (!setequal(first$set, second$set)) stop("Different families of sets.")
    second <- second[match(first$set, second$set), , drop = FALSE]
    if (!identical(first$target_key, second$target_key))
        stop("Matched antigen symbols differ between cohorts.")
    if (!identical(first$measure, second$measure) ||
        !identical(first$threshold, second$threshold) ||
        !identical(first$condition, second$condition) ||
        !identical(first$n_probes, second$n_probes))
        stop("Mismatched conditions, measures, thresholds or probe counts.")
    b <- pmax(first$p_burden, second$p_burden)
    s <- pmax(first$p_skat, second$p_skat)
    adj <- matrix(stats::p.adjust(c(b,s), "holm"), ncol = 2L)
    same <- is.finite(first$delta) & is.finite(second$delta) &
        first$delta * second$delta > 0
    data.frame(set = first$set, condition = first$condition, measure = first$measure,
               p_burden = b,
               p_skat = s, holm_burden = adj[,1], holm_skat = adj[,2],
               concordant_burden = same)
}
