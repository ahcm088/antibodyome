#' Test for association in both prespecified cohorts
#'
#' @param first,second Full results from [blocked_test()] on the same
#'   prespecified sets and condition, or complete families from the
#'   enumerated route. Use the same case coding, antigen definitions and
#'   threshold in both cohorts. The matched symbol multiset is checked, but
#'   assay equivalence still needs independent verification.
#' @param alpha Decision level the precision classification is read against.
#' @param conf.level Joint confidence of the reported bounds, simultaneous
#'   over every marginal tail in both cohorts.
#' @details
#' A claim requires evidence in both cohorts for the same score. For the
#' union null at least one component null holds, so the maximum p-value
#' is conservative whenever each true-null p-value is valid. Holm covers
#' all set-by-score claims in this family under arbitrary dependence.
#' Agreement of burden signs is an additional filter on association claims,
#' not a test of directional replicability. SKAT need not identify the
#' same antigens in both cohorts. Never supply a selected subset of rows.
#'
#' A conjunction p-value estimated from a finite number of draws is not the
#' tail it estimates, so each one is reported with bounds. Let \eqn{p_1} and
#' \eqn{p_2} be the two cohorts' tails for one hypothesis and
#' \eqn{[\ell_i, u_i]} bounds holding simultaneously, at joint level
#' `conf.level`, over all marginal tails in both cohorts. On the joint
#' coverage event every \eqn{\ell_i \le p_i \le u_i} at once, and the maximum
#' is monotone in each argument, so
#' \eqn{\max(\ell_1,\ell_2) \le \max(p_1,p_2) \le \max(u_1,u_2)}. The event is
#' the same one, so the confidence is unchanged. Taking a maximum therefore
#' costs no multiplicity, which is why the budget
#' `permutation_budget(n, cohorts = 2L)` reports width one for the two cohorts
#' and charges only the set-by-score hypotheses.
#'
#' Enumerated tails carry no sampling error and are reported as points, with
#' `precision` `"exact"` when both cohorts enumerated. Mixing an enumerated
#' cohort with a sampled one is allowed: a point is a valid interval.
#' `"below_or_at_alpha"` means the Holm-adjusted upper bound is at or under
#' `alpha`, so more draws cannot overturn the decision; `"above_alpha"` the
#' mirror; `"unresolved"` that the budget cannot decide the hypothesis and
#' the p-value alone must not be read as one.
#' @return One row per set with raw conjunction p-values, Holm-adjusted
#'   p-values, a burden direction agreement flag, and for each score the
#'   bounds `lower_*`, `upper_*`, their Holm-adjusted counterparts and the
#'   `precision_*` classification.
#' @examples
#' set.seed(5)
#' x <- matrix(rnorm(800), 40, dimnames = list(NULL, letters[1:20]))
#' fit <- function(i) blocked_test(x[i, ], list(A = letters[1:8]),
#'                                rep(0:1, 10), B = 99)
#' cohort_conjunction(fit(1:20), fit(21:40))
#' @export
cohort_conjunction <- function(first, second, alpha = 0.05, conf.level = 0.95) {
    check_probability(alpha, "alpha")
    check_probability(conf.level, "conf.level")
    check <- function(d) {
        cols <- c("set","condition","measure","threshold","family_size",
                  "target_key","n_probes","n_overlap","delta","p_burden",
                  "p_skat")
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
    lim <- conjunction_limits(first, second, alpha, conf.level)
    data.frame(set = first$set, condition = first$condition, measure = first$measure,
               p_burden = b,
               p_skat = s, holm_burden = adj[,1], holm_skat = adj[,2],
               concordant_burden = same, lim)
}

# The two cohorts' tails, scored and routed. Both routes report the counts the
# bounds need, but by different names: blocked_test() gives a budget `B` and a
# p-value of (1 + exceedances)/(1 + B), from which the count is recovered
# exactly, while the enumerated route gives `allocations` and the tail counts
# themselves. A family carrying neither cannot be bounded and is refused rather
# than bounded on a guess.
conjunction_tails <- function(d) {
    k <- nrow(d)
    p <- c(d$p_burden, d$p_skat)
    supported <- rep(d$n_probes > 0L & d$n_overlap > 0L, 2L)
    if (!is.null(d$allocations)) {
        if (is.null(d$tail_burden) || is.null(d$tail_skat))
            stop("Enumerated families must carry tail counts.")
        return(list(p = p, count = c(d$tail_burden, d$tail_skat),
                    B = rep(d$allocations, 2L), exact = rep(TRUE, 2L * k),
                    supported = supported))
    }
    if (is.null(d$B))
        stop("Results need a budget: `B` from blocked_test() or `allocations`.")
    # A sampled p-value is (1 + exceedances)/(1 + B) and so lives on that grid.
    # Rounding alone would accept a p-value from some other budget and turn it
    # into a count that was never observed, and the bounds built on it would
    # look like measurements. Off-grid input is refused instead. Only supported
    # rows are judged: an unsupported row was never tested.
    budget <- rep(d$B, 2L)
    exactly <- p * (budget + 1)
    count <- round(exactly) - 1
    if (any(supported & (!is.finite(count) | count < 0 | count > budget)))
        stop("Recovered tail counts are outside the budget.")
    if (any(supported & abs(exactly - round(exactly)) > 1e-6))
        stop("P-values are outside the budget's grid of attainable tails.")
    list(p = p, count = count, B = rep(d$B, 2L), exact = rep(FALSE, 2L * k),
         supported = supported)
}

# Bounds for the maximum of the two cohorts' tails. The marginal endpoints are
# taken simultaneously over every tail in both cohorts, which is what the
# proposition in the help page needs; the maximum of covering intervals covers
# the maximum, with no inflation, because the maximum is monotone in each
# argument. Holm then runs over the set-by-score hypotheses the conjunction
# actually claims, the same family the raw p-values are adjusted in.
conjunction_limits <- function(first, second, alpha, conf.level) {
    a <- conjunction_tails(first)
    b <- conjunction_tails(second)
    k <- length(a$count)
    sup <- c(a$supported, b$supported)
    cnt <- c(a$count, b$count)
    bud <- c(a$B, b$B)
    if (any(is.na(cnt[sup]) | is.na(bud[sup])))
        stop("Supported rows are missing tail counts or a budget.")
    # An unsupported set has no tail at all: the enumerated route records NA for
    # both its count and its allocations. Their endpoints are replaced below, so
    # any valid placeholder serves, while NA would break the interval arithmetic.
    cnt[!sup] <- 0
    bud[!sup] <- 1
    lim <- permutation_limits(cnt, bud, sup, alpha, conf.level)
    lo <- lim$lower
    hi <- lim$upper
    # Enumeration is not sampling. The tail is the whole reference set, so the
    # interval is the point; a Clopper-Pearson interval here would manufacture
    # uncertainty that the design removed.
    ex <- c(a$exact, b$exact)
    pv <- c(a$p, b$p)
    lo[ex] <- pv[ex]
    hi[ex] <- pv[ex]
    sup <- c(a$supported, b$supported)
    lo[!sup] <- hi[!sup] <- 1
    keep <- a$supported & b$supported
    low <- pmax(lo[seq_len(k)], lo[k + seq_len(k)])
    high <- pmax(hi[seq_len(k)], hi[k + seq_len(k)])
    low[!keep] <- high[!keep] <- 1
    hl <- stats::p.adjust(low, "holm")
    hh <- stats::p.adjust(high, "holm")
    status <- ifelse(hh <= alpha, "below_or_at_alpha",
                     ifelse(hl > alpha, "above_alpha", "unresolved"))
    status[a$exact & b$exact] <- "exact"
    status[!keep] <- "unsupported"
    low[!keep] <- high[!keep] <- hl[!keep] <- hh[!keep] <- NA_real_
    n <- nrow(first)
    pick <- function(v, j) v[(j - 1L) * n + seq_len(n)]
    out <- lapply(1:2, function(j)
        data.frame(lower = pick(low, j), upper = pick(high, j),
                   holm_lower = pick(hl, j), holm_upper = pick(hh, j),
                   precision = pick(status, j)))
    names(out[[1]]) <- paste0(names(out[[1]]), "_burden")
    names(out[[2]]) <- paste0(names(out[[2]]), "_skat")
    cbind(out[[1]], out[[2]])
}
