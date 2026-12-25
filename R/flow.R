#' Run a prespecified marginal panel analysis with design checks (experimental)
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @inheritParams permutation_budget
#' @param ... Reserved. Name all arguments after `strata`.
#' @param question Required. Use `"panel"` for one joint hypothesis per
#'   panel or `"component"` for separate hypotheses by score and measure.
#'   Prespecify one family before comparing groups.
#' @param batch Optional technical batch vector or metadata column name.
#'   If supplied, restrict permutations to the intersections with strata.
#' @param exchangeable Have you justified uniform label allocation conditional
#'   on group counts within the final blocks? Defaults to FALSE (QC only).
#' @param max_allocations Positive integer upper limit for exact enumeration.
#' @param B Optional fixed number of Monte Carlo draws if the design exceeds
#'   the enumeration limit. NULL (default) forbids a Monte Carlo fallback.
#' @details
#' Uses [quality_control()] and either [test_panels_joint()] or
#' [test_panels()] with both calls (threshold 3) and ranks, burden and SKAT.
#' No normalization, imputation, sample removal or family selection is
#' performed. Declare known design restrictions. Without strata or batch
#' the entire cohort is one block. QC cannot establish exchangeability,
#' detect omitted confounders or justify treating replicates as independent.
#' Mixed blocks support the contrast. All sera enter the transformations.
#'
#' Prespecify the enumeration limit, optional budget and seed. Method choice
#' uses only within-block counts, unchanged by the allowed permutations.
#' Use the full planned family for Holm adjustment, even for missing panels.
#' A Monte Carlo decision is reported as resolved only if the simultaneous
#' bounds for the enumerated result and the point decision agree at alpha.
#' Bounds can remain wide. Do not rerun until a preferred decision occurs.
#' In either family, `plan$zero_hit_B` gives the minimum number of draws
#' for even a zero-exceedance upper bound to reach the first Holm cutoff.
#' See [permutation_budget()] with two representations. For joint tests the
#' factor of four in the upper bound offsets the smaller family size.
#' A smaller budget may still produce point rejections, all unresolved.
#' Non-rejection does not establish equivalence. For outside matching use
#' [test_panels()] directly with a separately justified plan.
#'
#' @section Experimental status:
#' The label means the arguments and the returned structure may change
#' without a deprecation cycle, and that a result should not carry a
#' published claim on its own. This function adds no statistics of its own:
#' it checks the design, picks the route, calls one of the two tests and
#' then turns `reject` into `decision`. The pieces are validated; the
#' composition is what the label still covers.
#'
#' Three properties of the composition hold by inspection and are the reason
#' the gap is smaller than it looks. `decision` never creates a rejection:
#' every branch after the first can only replace a value with `unresolved`,
#' `constant` or `unsupported`, so the rejections it reports are a subset of
#' the test's and its familywise error is bounded by the test's. Below the
#' floor in `plan$zero_hit_B` no rejection can be reported as certified,
#' because no simultaneous upper bound reaches the first Holm cutoff. And
#' the route depends only on block sizes and case counts, which the allowed
#' permutations leave unchanged, so it cannot be steered by the outcome.
#'
#' The conditions that would retire the label, with their thresholds, are
#' fixed in `logs/antibodyome_criterio_experimental.md` of the research
#' monorepo, which lists the enumerated and the Monte Carlo route
#' separately. That monorepo is private while the thesis is unpublished.
#' @return An `antibodyome_analysis` with `plan` (including the family size,
#'   overlap and allocation count, possibly Inf), `blocks` (sample mapping),
#'   `qc`, `method`, `reason`, `fit` (original test) and `results`.
#'   An abstention returns NULL for fit and results, for example without
#'   exchangeability confirmation, complete log measurements, overlap,
#'   probe coverage, usable scale for calls or a sufficient budget.
#'   Invalid inputs and numerical errors stop the analysis.
#'   Otherwise results retains the method's `reject` and adds `decision`
#'   (`reject`, `not_rejected`, `unresolved`, `unsupported` or `constant`).
#'   A fixed total flags burden only. Other components can still vary.
#' @examples
#' x <- simulate_antibodyome(n = 12, p = 20)
#' sets <- list(first = paste0("P", 1:4), absent = "other")
#' analyze_panels(x, sets, "group", question = "panel", batch = "batch")
#' # For illustration assume the simulated design justifies these exchanges.
#' fit <- analyze_panels(x, sets, "group", question = "panel",
#'                      batch = "batch", exchangeable = TRUE)
#' fit$results
#' @export
analyze_panels <- function(x, sets, group, strata = NULL, ..., question,
                           batch = NULL, exchangeable = FALSE,
                           max_allocations = 100000L, B = NULL, seed = 1L,
                           alpha = .05, conf.level = .95) {
    if (...length()) stop("Name all arguments after strata. No additional arguments are supported.")
    if (missing(question) || !is.character(question) || length(question) != 1L ||
        !question %in% c("panel", "component"))
        stop("Prespecify question as 'panel' or 'component'.")
    if (!is.logical(exchangeable) || length(exchangeable) != 1L || is.na(exchangeable))
        stop("Use TRUE or FALSE for exchangeable.")
    whole <- function(z, lower) is.numeric(z) && length(z) == 1L && is.finite(z) &&
        z >= lower && z == floor(z) && z < .Machine$integer.max
    if (!whole(max_allocations, 1)) stop("Invalid max_allocations.")
    if (!is.null(B) && !whole(B, 1)) stop("Invalid B.")
    if (!whole(seed, 0)) stop("Invalid seed.")
    check_probability(alpha, "alpha")
    check_probability(conf.level, "conf.level")
    validate_data(x)
    if (is.null(sets)) stop("Supply a named list of sets.")
    n <- nrow(x$intensities)
    labels <- function(key) {
        if (is.null(key)) return(rep(1L, n))
        v <- metadata_value(x, key)
        if (anyNA(v) || any(!nzchar(trimws(as.character(v)))))
            stop("Missing block or batch identifiers.")
        v
    }
    s <- labels(strata)
    b <- labels(batch)
    # Encode pairs of integer IDs, never concatenate the original labels.
    id <- paste(match(s, unique(s)), match(b, unique(b)))
    block <- match(id, unique(id))
    blocks <- data.frame(sample_id = rownames(x$intensities), stratum = s,
                         batch = b, block = block, row.names = NULL)
    g <- metadata_value(x, group)
    if (is.character(g) || anyNA(g)) stop("Use complete 0/1, logical or factor groups.")
    if (is.factor(g) && nlevels(g) == 1L) g <- rep(0L, n)
    if (is.numeric(g) && all(g %in% 0:1)) g <- as.logical(g)
    g <- resolve_group(g, n)
    both <- length(unique(g)) == 2L
    qc <- quality_control(x, group = if (both) g, strata = if (both) block,
                          batch = batch, sets = sets)
    size <- tabulate(block)
    cases <- tabulate(block[g == 1L], nbins = length(size))
    mixed <- cases > 0 & cases < size
    overlap <- sum(size[mixed])
    count <- prod(round(choose(size, cases)))
    tests <- length(sets) * if (question == "panel") 1 else 4
    budget <- permutation_budget(length(sets), 2L, alpha, conf.level)
    plan <- list(question = question, tests = tests, exchangeable = exchangeable,
                 n = n, n_overlap = overlap, allocations = count,
                 max_allocations = max_allocations, B = B, seed = seed,
                 alpha = alpha, conf.level = conf.level, zero_hit_B = budget$zero_hit_B)
    finish <- function(reason, method = "abstain", fit = NULL, results = NULL)
        structure(list(plan = plan, blocks = blocks, qc = qc, method = method,
                       reason = reason, fit = fit, results = results),
                  class = "antibodyome_analysis")
    if (n < 3L) return(finish("too_few_samples"))
    if (!both) return(finish("single_group"))
    if (!overlap) return(finish("no_overlap"))
    if (!exchangeable) return(finish("exchangeability_unconfirmed"))
    if (x$scale != "log") return(finish("log_scale_required"))
    if (anyNA(x$intensities)) return(finish("incomplete_measurements"))
    if (!any(qc$coverage$probes > 0)) return(finish("no_probes"))
    if (!any(qc$probes$mad > 0)) return(finish("no_positive_mad"))
    if (count <= max_allocations) {
        method <- "exact"
        reason <- "within_enumeration_limit"
        options <- list(max_allocations = max_allocations)
    } else {
        if (is.null(B)) return(finish("enumeration_limit_exceeded"))
        if (1/(B + 1) > alpha/tests) return(finish("insufficient_budget"))
        method <- "monte_carlo"
        reason <- "prespecified_simulation_budget"
        options <- list(B = B, seed = seed, conf.level = conf.level)
    }
    args <- list(x = x, sets = sets, group = g, strata = block, method = method, alpha = alpha)
    fit <- if (question == "panel") do.call(test_panels_joint, c(args, options)) else
        do.call(test_panels, c(args, options, list(measure = "both")))
    d <- fit$results
    d$decision <- analysis_decision(d, method)
    finish(reason, method, fit, d)
}

analysis_decision <- function(d, method) {
    decision <- ifelse(d$reject, "reject", "not_rejected")
    if (method == "monte_carlo") {
        agree <- (d$reject & d$precision == "below_or_at_alpha") |
            (!d$reject & d$precision == "above_alpha")
        decision[!agree] <- "unresolved"
    }
    constant <- d$status == "no_variation"
    if ("score" %in% names(d))
        constant <- constant | (d$status == "constant_total" & d$score == "burden")
    decision[constant] <- "constant"
    decision[d$status %in% c("no_overlap", "no_probes")] <- "unsupported"
    decision
}

#' @export
print.antibodyome_analysis <- function(x, ...) {
    cat("Experimental marginal analysis for", x$plan$question, "hypotheses\n")
    cat("Sera in mixed blocks:", x$plan$n_overlap, "of", x$plan$n,
        "| Planned tests:", x$plan$tests, "\n")
    cat("Method:", x$method, "| Reason:", x$reason, "\n")
    if (x$plan$allocations > x$plan$max_allocations &&
        x$reason %in% c("enumeration_limit_exceeded", "insufficient_budget",
                        "prespecified_simulation_budget")) {
        cat("Minimum draws for a possible resolved rejection:", x$plan$zero_hit_B, "\n")
        if (!is.null(x$plan$B) && x$plan$B < x$plan$zero_hit_B)
            cat("This budget cannot resolve any rejection.\n")
    }
    if (!is.null(x$results)) {
        columns <- c("set", "measure", "score", "status", "holm", "decision")
        print(x$results[intersect(columns, names(x$results))], row.names = FALSE)
    }
    invisible(x)
}
