check_probability <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1)
        stop(name, " must be strictly between zero and one.")
}

#' Plan permutation resolution for prespecified antigen sets
#'
#' @param n_sets Number of prespecified sets, including absent targets.
#' @param representations Number of representations included in one family.
#' @param alpha Family-wise significance level.
#' @param conf.level Simultaneous Monte Carlo confidence level.
#' @param scores Number of scores computed per set per representation.
#'   Two, burden and the variance component, in every test this package
#'   performs. Raise it only to plan a wider component set, such as a grid
#'   of convex combinations of the two, and state the grid in the protocol.
#' @param cohorts Number of cohorts whose evidence a single claim requires.
#'   Two for [cohort_conjunction()], where the maximum over cohorts leaves
#'   one hypothesis per score while both tail probabilities still need
#'   bounding.
#' @param union Whether one hypothesis per set combines its components, as
#'   in [test_panels_joint()], instead of one hypothesis per component.
#' @details Let K be the number of hypotheses entering Holm, L the number
#'   of marginal binomial probabilities to bound, and d the multiplier on
#'   the smallest upper endpoint, which is the number of components a set
#'   combines under `union` and one otherwise. The first Holm cutoff is
#'   alpha/K. With B draws and no exceedances the smallest corrected raw
#'   permutation p-value is 1/(B+1). A simultaneous two-sided binomial
#'   upper endpoint for the underlying tail probability is 1 - q^(1/B),
#'   where q = (1 - conf.level)/(2 * L), and it must reach alpha/(d * K).
#'
#'   Combining components into one hypothesis does not by itself change
#'   `zero_hit_B`, because d rises exactly as K falls. A conjunction does
#'   change it, because the maximum over cohorts halves K while L stays.
#'   Widening the component set raises it in proportion, which is what
#'   makes a grid of combinations expensive rather than free.
#' @return One row giving L as `tests`, K as `hypotheses`, d as `width`,
#'   the first Holm cutoff, the minimum B for a point value to reach that
#'   cutoff, and the minimum B for the upper endpoint to reach it with zero
#'   exceedances. Both budgets assume the most favourable tail counts; ties,
#'   constant statistics and limited support may preclude them. Neither
#'   guarantees precision near the threshold.
#'   Fix the budget before testing. Do not keep sampling until rejection.
#' @examples
#' permutation_budget(10)
#' permutation_budget(10, representations = 2)
#' # Ten panels tested jointly over burden and the variance component in two
#' # representations, then over a grid of eight convex combinations instead.
#' permutation_budget(10, representations = 2, union = TRUE)
#' permutation_budget(10, representations = 2, scores = 8, union = TRUE)
#' @export
permutation_budget <- function(n_sets, representations = 1L, alpha = .05,
                               conf.level = .95, scores = 2L, cohorts = 1L,
                               union = FALSE) {
    valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) &&
        x >= 1 && x <= .Machine$integer.max && x == floor(x)
    if (!valid(n_sets) || !valid(representations) || !valid(scores) ||
        !valid(cohorts))
        stop("Supply positive integer counts of sets, representations, scores and cohorts.")
    if (!is.logical(union) || length(union) != 1L || is.na(union))
        stop("union must be TRUE or FALSE.")
    check_probability(alpha, "alpha")
    check_probability(conf.level, "conf.level")
    components <- scores * representations
    tests <- components * n_sets * cohorts
    hypotheses <- if (union) n_sets else components * n_sets
    width <- if (union) components else 1
    cutoff <- alpha / hypotheses
    tail <- (1 - conf.level) / (2 * tests)
    data.frame(tests = tests, hypotheses = hypotheses, width = width,
               first_cutoff = cutoff,
               minimum_B = ceiling(hypotheses / alpha) - 1,
               zero_hit_B = ceiling(log(tail) / log1p(-alpha / (width * hypotheses))))
}

#' Audit Monte Carlo precision and Holm decisions from blocked tests
#'
#' @param x A complete result from [blocked_test()] with the original
#'   unrounded p-values and budget.
#' @param second Optional second complete result for the other representation
#'   on the same marginal panels. Supply it if either representation may be
#'   chosen for a claim. Verify that sera, group coding, blocks and probe
#'   definitions are the same. Aggregate output cannot verify their identity.
#' @inheritParams permutation_budget
#' @details Inverts the plus-one p-value to count exceedances. Two-sided
#'   Clopper-Pearson intervals use Bonferroni across all scores, including
#'   unsupported contrasts. The limits bound the conditional permutation
#'   tail probability given the data. They are not intervals for a biological
#'   effect. Applying the monotone Holm adjustment to both endpoint vectors
#'   bounds ideal adjusted tails jointly, allowing dependent scores.
#'
#'   The reported rejection uses the observed finite-budget p-values.
#'   The precision flag separately indicates whether the ideal Holm decision
#'   is resolved by these bounds. Never use this flag as a stopping rule.
#' @return A data frame with one row per set, representation and score.
#'   p and holm are raw and family-adjusted permutation p-values. lower and
#'   upper bound the ideal raw tail, holm_lower and holm_upper its adjustment.
#'   A contrast without matched probes or mixed blocks stays at p = 1
#'   in the family, with unavailable exceedances and limits. delta is
#'   the signed burden contrast only. delta_per_probe divides it by the
#'   matched probe count. Ranks and binary calls have different units.
#' @references Phipson and Smyth (2010), \doi{10.2202/1544-6115.1585}.
#' @examples
#' x <- simulate_antibodyome()
#' panels <- list(first = c("P1","P2"), absent = "other")
#' a <- blocked_test(x, panels, "group", "batch", B = 999)
#' b <- blocked_test(x, panels, "group", "batch", measure = "ranks", B = 999)
#' permutation_diagnostics(a, b)
#' @export
permutation_diagnostics <- function(x, second = NULL, alpha = .05, conf.level = .95) {
    check_test_family(x)
    paired <- !is.null(second)
    if (paired) {
        check_test_family(second)
        if (!setequal(x$set, second$set))
            stop("The two families must have the same sets.")
        second <- second[match(x$set, second$set), , drop = FALSE]
        if (!setequal(c(x$measure, second$measure), c("calls", "ranks")) ||
            any(x$condition != "marginal") || any(second$condition != "marginal") ||
            any(x$target_key != second$target_key) || any(x$n_probes != second$n_probes) ||
            any(x$n_overlap != second$n_overlap))
            stop("Expected matching marginal panels for calls and ranks.")
        x <- rbind(x, second)
    }
    budget <- permutation_budget(nrow(x), alpha = alpha, conf.level = conf.level)
    p <- c(x$p_burden, x$p_skat)
    B <- rep(as.numeric(x$B), 2)
    count <- round(p * (B + 1)) - 1
    if (any(count < 0 | count > B | abs(p - (count + 1)/(B + 1)) > 1e-12))
        stop("Supply original p-values on the fixed permutation grid.")
    supported <- rep(x$n_overlap > 0 & x$n_probes > 0, 2)
    if (any(!supported & p != 1)) stop("Unsupported contrasts must have p = 1.")
    limits <- permutation_limits(count, B, supported, alpha, conf.level)
    adjusted <- stats::p.adjust(p, "holm")
    count[!supported] <- NA_real_
    delta <- c(x$delta, rep(NA_real_, nrow(x)))
    delta[!supported] <- NA_real_
    data.frame(set = rep(x$set, 2), measure = rep(x$measure, 2),
               condition = rep(x$condition, 2),
               score = rep(c("burden", "skat"), each = nrow(x)),
               n_probes = rep(x$n_probes, 2), n_overlap = rep(x$n_overlap, 2),
               delta = delta, delta_per_probe = delta / rep(x$n_probes, 2),
               tests = budget$tests, B = B, min_p = 1/(B + 1),
               reaches_first_cutoff = B >= budget$minimum_B,
               exceedances = count, p = p, holm = adjusted,
               alpha = alpha, reject = adjusted <= alpha, conf.level = conf.level,
               limits, row.names = NULL)
}

permutation_limits <- function(count, B, supported, alpha, conf.level) {
    q <- (1 - conf.level)/(2 * length(count))
    lo <- rep(0, length(count))
    hi <- rep(1, length(count))
    i <- count > 0
    lo[i] <- stats::qbeta(q, count[i], B[i] - count[i] + 1)
    i <- count < B
    hi[i] <- stats::qbeta(q, count[i] + 1, B[i] - count[i], lower.tail = FALSE)
    lo[!supported] <- hi[!supported] <- 1
    low <- stats::p.adjust(lo, "holm")
    high <- stats::p.adjust(hi, "holm")
    status <- ifelse(high <= alpha, "below_or_at_alpha",
                     ifelse(low > alpha, "above_alpha", "unresolved"))
    status[!supported] <- "unsupported"
    lo[!supported] <- hi[!supported] <- low[!supported] <- high[!supported] <- NA_real_
    data.frame(lower = lo, upper = hi, holm_lower = low, holm_upper = high,
               precision = status, row.names = NULL)
}

check_test_family <- function(x) {
    required <- c("set", "family_size", "condition", "measure", "target_key",
                  "B", "n_overlap", "n_probes", "delta", "p_burden", "p_skat")
    if (!is.data.frame(x) || !nrow(x) || !all(required %in% names(x)) ||
        anyNA(x[setdiff(required, "delta")]) || any(x$family_size != nrow(x)) ||
        anyDuplicated(x$set) || any(!nzchar(x$set)) ||
        length(unique(x$condition)) != 1L || length(unique(x$measure)) != 1L ||
        !all(x$measure %in% c("calls", "ranks")) ||
        !all(x$condition %in% c("marginal", "outside")) ||
        (x$condition[1] == "outside" && x$measure[1] == "ranks"))
        stop("Expected one complete blocked_test family with unique sets.")
    for (field in c("B", "n_probes", "n_overlap")) {
        v <- x[[field]]
        if (!is.numeric(v) || any(!is.finite(v) | v != floor(v) | v < 0 |
                                   v > .Machine$integer.max))
            stop("Invalid budget or support counts.")
    }
    if (length(unique(x$B)) != 1L || x$B[1] < 1)
        stop("Expected a fixed positive budget.")
    if (!is.numeric(x$delta) || any(!is.finite(x$delta[x$n_probes > 0 & x$n_overlap > 0])))
        stop("Invalid burden contrast.")
    for (p in list(x$p_burden, x$p_skat))
        if (!is.numeric(p) || any(!is.finite(p) | p <= 0 | p > 1))
            stop("Invalid permutation p-values.")
}
