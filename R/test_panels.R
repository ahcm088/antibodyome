#' Test a prespecified family of panels and audit the results
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @inheritParams permutation_budget
#' @param measure Use binary `"calls"`, fractional `"ranks"`, or `"both"`
#'   in a single Holm family. Only calls allow outside conditioning.
#'   When both measures are requested, threshold applies only to calls.
#' @param method Use fixed-budget `"monte_carlo"` draws (default) or
#'   `"exact"` enumeration of all distinct label allocations. Omit B,
#'   seed and conf.level for exact enumeration.
#' @param max_allocations Maximum allocations per supported panel for
#'   exact enumeration. If any exceeds this limit, the full analysis stops.
#'   Inspect log10_allocations in [panel_support()] before large analyses.
#' @details Decide on panels, blocks, measurements and permutation budget
#'   before comparing groups. This wrapper combines the diagnostics of
#'   [panel_support()] and [panel_scores()] with
#'   the scores of [blocked_test()] on one complete log-scale experiment. When both
#'   measures are requested it uses the same group coding, blocks, seed
#'   and budget for both. It always retains the full planned family, even
#'   for missing panels or fixed scores. No automatic method selection or
#'   early stopping is performed. See [blocked_test()] for assumptions.
#'
#'   Exact enumeration fixes the number of cases within each block, including
#'   panel-specific outside counts when requested. Every allocation, including
#'   the observed one, enters once. Both methods count ties in the upper tail.
#'   Exact enumeration removes Monte Carlo uncertainty. Exchangeability is
#'   still a design assumption. No support means p = 1 in either method.
#'
#'   Family adjustment includes both scores for every set and every
#'   requested representation. Use `results$holm` for this family. The
#'   component results in `tests` retain single-measure adjustments for
#'   compatibility. Precision refers only to the Monte Carlo draws.
#' @return An object with components
#' * `results`, the [permutation_diagnostics()] table for Monte Carlo,
#'   or an exact table with allocations, inclusive tail_count and the
#'   smallest attainable raw p-value per score (min_p, including ties).
#'   reaches_first_cutoff compares min_p to alpha divided by the number of
#'   tests. Later Holm cutoffs may be larger. Both tables show support status,
#'   varying probe counts and the threshold used for calls. Only burden
#'   has a signed contrast. SKAT does not establish heterogeneity.
#' * `support` and `tests`, lists indexed by measure with complete
#'   panel diagnostics and blocked test outputs.
#' * `scores`, [panel_scores()] results for each representation. These
#'   diagnostics are descriptive and never change family adjustment.
#' * `method`, `budget` and `seed`. For exact enumeration the budget is
#'   the allocation limit and the seed is NULL.
#'
#'   `plot(result)` returns a ggplot2 chart of adjusted permutation p-values
#'   on a square-root axis, with simultaneous bounds for Monte Carlo. Unsupported
#'   comparisons are marked at one without bounds.
#' @examples
#' x <- simulate_antibodyome(n = 40, p = 50, effect = 1)
#' sets <- list(first = paste0("P", 1:5), second = paste0("P", 6:10))
#' fit <- test_panels(x, sets, "group", "batch", measure = "both", B = 999)
#' fit$results[c("set", "measure", "score", "status", "holm", "precision")]
#' fit$support$calls$blocks
#' fit$scores$ranks$probes
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit)
#' small <- simulate_antibodyome(n = 12, p = 20)
#' test_panels(small, sets, "group", "batch", method = "exact", measure = "both")
#' @export
test_panels <- function(x, sets, group, strata = NULL,
                        condition = c("marginal", "outside"),
                        threshold = 3, B = 9999L, seed = 1L,
                        measure = c("calls", "ranks", "both"),
                        alpha = .05, conf.level = .95,
                        method = c("monte_carlo", "exact"), max_allocations = 100000L) {
    condition <- match.arg(condition)
    measure <- match.arg(measure)
    method <- match.arg(method)
    exact <- method == "exact"
    if (condition == "outside" && measure != "calls")
        stop("Only calls support outside conditioning.")
    if (measure == "ranks" && !missing(threshold))
        stop("Ranks do not use a threshold.")
    measures <- if (measure == "both") c("calls", "ranks") else measure
    positive_integer <- function(z) is.numeric(z) && length(z) == 1L &&
        is.finite(z) && z >= 1 && z == floor(z) && z <= .Machine$integer.max
    if (exact) {
        if (!missing(B) || !missing(seed) || !missing(conf.level))
            stop("Omit B, seed and conf.level for exact enumeration.")
        if (!positive_integer(max_allocations)) stop("Invalid max_allocations.")
        check_probability(alpha, "alpha")
        budget <- data.frame(max_allocations = max_allocations)
        seed <- NULL
    } else {
        if (!missing(max_allocations)) stop("max_allocations requires exact enumeration.")
        budget <- permutation_budget(length(sets), length(measures), alpha, conf.level)
        if (!positive_integer(B)) stop("Use a positive integer permutation budget B.")
        if (B < budget$minimum_B)
            warning("The first Holm cutoff is unreachable. The planned family requires B >= ",
                    budget$minimum_B, " for a possible rejection.")
    }
    support <- tests <- scores <- list()
    for (m in measures) {
        args <- list(sets = sets, group = group, strata = strata,
                     condition = condition, measure = m)
        if (m == "calls") args$threshold <- threshold
        details <- do.call(panel_details, c(list(x = x,
            exact_limit = if (exact) max_allocations), args))
        support[[m]] <- details$support
        scores[[m]] <- details$scores
        tests[[m]] <- if (exact) details$exact else
            do.call(blocked_test, c(list(Y = x, B = B, seed = seed), args))
    }
    out <- if (exact) exact_decisions(tests, alpha) else
        permutation_diagnostics(tests[[1]], if (measure == "both") tests[[2]],
                                alpha, conf.level)
    info <- do.call(rbind, unname(lapply(support, "[[", "panels")))
    # permutation_diagnostics stacks complete families, first burden then SKAT.
    idx <- rep(seq_len(nrow(info)), 2L)
    stopifnot(identical(out$set, info$set[idx]), identical(out$measure, info$measure[idx]),
              all(out$n_probes == info$n_probes[idx]), all(out$n_overlap == info$n_overlap[idx]))
    for (key in c("threshold", "n_varying", "status")) out[[key]] <- info[[key]][idx]
    structure(list(results = out, support = support, tests = tests, scores = scores,
                   budget = budget, seed = seed, method = method), class = "antibodyome_tests")
}

#' @export
print.antibodyome_tests <- function(x, ...) {
    d <- x$results
    cat(nrow(d), "tests in one Holm family at alpha =", d$alpha[1])
    if (identical(x$method, "exact")) cat(" with exact enumeration\n")
    else cat(" with", d$B[1], "permutations per available panel\n")
    cat("Rejected:", sum(d$reject))
    if (!identical(x$method, "exact"))
        cat(" | Unresolved Monte Carlo decisions:", sum(d$precision == "unresolved"))
    cat(" | Unsupported:", sum(d$precision == "unsupported"), "\n")
    print(d[c("set", "measure", "score", "n_varying", "status", "holm", "precision")],
          row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_tests <- function(x, ...) {
    check_plotting()
    d <- x$results
    d$panel <- factor(d$set, levels = rev(unique(d$set)))
    d$decision <- ifelse(d$precision == "unsupported", "Unavailable",
                         ifelse(d$reject, "Rejected", "Retained"))
    d$score <- ifelse(d$score == "skat", "SKAT", "Burden")
    supported <- d[d$precision != "unsupported", , drop = FALSE]
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$holm, .data$panel)) +
        ggplot2::geom_vline(xintercept = d$alpha[1], colour = "#626E78", linetype = 2)
    subtitle <- "Exact enumeration"
    if (!identical(x$method, "exact")) {
        subtitle <- paste0(100 * d$conf.level[1], "% simultaneous Monte Carlo bounds")
        p <- p + ggplot2::geom_segment(data = supported, linewidth = .8, colour = "#7991A3",
            ggplot2::aes(x = .data$holm_lower, xend = .data$holm_upper, yend = .data$panel))
    }
    p +
        ggplot2::geom_point(ggplot2::aes(colour = .data$decision, shape = .data$decision),
                            size = 2.6) +
        ggplot2::scale_colour_manual(values = c(Rejected = "#AC4920", Retained = "#166D74",
                                                Unavailable = "#636363")) +
        ggplot2::scale_shape_manual(values = c(Rejected = 17, Retained = 16, Unavailable = 4)) +
        ggplot2::scale_x_sqrt(limits = c(0, 1), breaks = c(0, .05, .25, .5, 1)) +
        ggplot2::facet_grid(measure ~ score) +
        ggplot2::labs(title = "Panel tests", x = "Holm-adjusted p-value", y = NULL,
                      subtitle = paste0(subtitle, ", dashed line at ", d$alpha[1])) +
        repertoire_theme()
}
