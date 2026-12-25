#' Inspect panel support before testing
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @details Use the same complete log-scale experiment, groups, blocks and
#'   transformations as in [blocked_test()]. No permutations are drawn.
#'   Changing panels or representations after inspecting group-dependent
#'   diagnostics can invalidate the planned family. Keep unsupported sets.
#'
#'   For a block with a cases and b controls, the conditional variance of
#'   the signed score of a fixed measurement is a*b/(a+b) times its sample
#'   variance in that block, under uniform label allocation. Sum across
#'   independent blocks. Using panel row sums gives the expected burden
#'   statistic. Adding the individual probe variances gives expected SKAT.
#'   These are null moments, not effect estimates or evidence of association.
#'   Positive expectations do not guarantee that a squared statistic varies
#'   across allocations. This diagnostic cannot verify exchangeability.
#'
#' @return A list with three data frames.
#' * `panels` gives symbol coverage, matched and varying probe counts,
#'   sera in mixed blocks (`n_overlap`), block counts, sum of the block
#'   weights a*b/(a+b), and log base 10 of the number of possible label
#'   allocations. The number of distinct scores may be much smaller.
#'   Null expectations are missing without probes or overlap. Status
#'   distinguishes `no_probes`, `no_overlap`, `no_variation`,
#'   `constant_total` (individual probes vary but the panel total is fixed
#'   within each mixed block) and `variable_total`.
#'   For outside matching, `base_overlap` counts sera in mixed blocks
#'   before adding outside counts. `lost_cases` and `lost_controls`
#'   count those no longer in mixed blocks. `weight_retained` is the
#'   ratio of summed block weights after and before matching, missing
#'   when there was no initial overlap. It can fall even when no sera
#'   are lost. These summaries cannot detect residual confounding.
#' * `blocks` gives group counts, weights and outside counts when applicable,
#'   including single-group strata. Blocks are specific to each panel.
#' * `probes` identifies matched probes and variation within at least one
#'   mixed block. Repeated symbols retain separate probes. Use
#'   `plot(result)` for a ggplot2 summary of coverage and support.
#' @examples
#' x <- simulate_antibodyome()
#' sets <- list(first = c("P1", "P2"), absent = "other")
#' s <- panel_support(x, sets, "group", "batch", measure = "ranks")
#' s$panels
#' s$probes
#' panel_support(x, sets, "group", "batch", condition = "outside")$blocks
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(s)
#' @export
panel_support <- function(x, sets, group, strata = NULL,
                          condition = c("marginal", "outside"),
                          threshold = 3, measure = c("calls", "ranks")) {
    panel_details(x, sets, group, strata, condition, threshold, measure,
                  threshold_given = !missing(threshold), observed = FALSE)$support
}

# One preparation path keeps outside counts, probe matching and the two
# transformations identical in pre-test support and observed diagnostics.
panel_details <- function(x, sets, group, strata = NULL,
                          condition = c("marginal", "outside"),
                          threshold = 3, measure = c("calls", "ranks"),
                          threshold_given = !missing(threshold), observed = TRUE,
                          exact_limit = NULL) {
    validate_data(x)
    condition <- match.arg(condition)
    measure <- match.arg(measure)
    if (measure == "ranks" && (condition != "marginal" || threshold_given))
        stop("Ranks require marginal blocks and no threshold.")
    if (x$scale != "log") stop("Supply log-scale measurements for testing.")
    Y <- x$intensities
    n <- nrow(Y)
    if (n < 3L || anyNA(Y)) stop("Supply at least three completely measured sera.")
    if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))
        stop("Use a finite threshold.")
    g <- inspection_group(x, group)
    strata <- if (is.null(strata)) rep("all", n) else metadata_value(x, strata)
    if (anyNA(strata)) stop("Missing block assignments.")
    base <- match(strata, unique(strata))
    if (condition == "outside") {
        n_base <- tabulate(base)
        a_base <- tabulate(base[g == 1], nbins = length(n_base))
        mixed_base <- (a_base > 0 & a_base < n_base)[base]
        base_weight <- sum(as.numeric(a_base) * (n_base - a_base) / n_base)
    }
    symbols <- x$annotation$symbol
    if (is.null(sets)) stop("Supply a named list of sets.")
    coverage <- panel_coverage(symbols, sets)
    M <- blocked_measurements(Y, measure, threshold)
    # Twice the average rank is an integer even with ties. This prevents
    # roundoff from hiding exact cancellation in a sum of fractional ranks.
    scale <- if (measure == "ranks") 2 * n else 1
    if (measure == "ranks") M <- round(M * scale)
    total <- rowSums(M)
    rows <- lapply(seq_along(sets), function(i) {
        key <- names(sets)[i]
        cols <- which(symbols %in% sets[[i]])
        A <- M[, cols, drop = FALSE]
        block <- base
        outside <- rep(NA_real_, n)
        if (condition == "outside") {
            outside <- total - rowSums(A)
            block <- interaction(base, outside, drop = TRUE)
        }
        b <- match(block, unique(block))
        first <- which(!duplicated(b))
        size <- tabulate(b)
        cases <- tabulate(b[g == 1], nbins = length(size))
        controls <- size - cases
        weight <- as.numeric(cases) * controls / size
        mixed <- weight > 0
        overlap <- sum(size[mixed])
        blocks <- data.frame(set = key, stratum = as.character(strata[first]),
                             outside = outside[first], cases = cases, controls = controls,
                             mixed = mixed, weight = weight, row.names = NULL)
        varying <- rep(FALSE, length(cols))
        burden <- skat <- NA_real_
        if (length(cols) && overlap) {
            # Subtract a block reference before centring to keep constant
            # columns exactly zero. Pure blocks have zero weight.
            X <- cbind(A, rowSums(A))
            X <- X - X[first[b], , drop = FALSE]
            means <- rowsum(X, b, reorder = FALSE) / size
            w <- weight / pmax(1, size - 1L)
            variance <- colSums((X - means[b, , drop = FALSE])^2 * w[b]) / scale^2
            varying <- variance[seq_along(cols)] > 0
            burden <- unname(variance[length(cols) + 1L])
            skat <- sum(variance[seq_along(cols)])
        }
        status <- if (!length(cols)) "no_probes" else if (!overlap) "no_overlap" else
            if (!any(varying)) "no_variation" else if (burden == 0) "constant_total" else
                "variable_total"
        probes <- data.frame(set = rep(key, length(cols)), probe_id = colnames(Y)[cols],
                             symbol = symbols[cols], varying = varying, row.names = NULL)
        panels <- data.frame(set = key, measure = measure, condition = condition,
                             threshold = if (measure == "calls") threshold else NA_real_,
                             requested = coverage$requested[i], matched = coverage$matched[i],
                             n_probes = length(cols), n_varying = sum(varying), n = n,
                             n_overlap = overlap, n_blocks = length(size), n_mixed = sum(mixed),
                             weight = sum(weight), log10_allocations = sum(lchoose(size, cases))/log(10),
                             expected_burden = burden, expected_skat = skat, status = status)
        if (condition == "outside") {
            lost <- mixed_base & !mixed[b]
            panels$base_overlap <- sum(mixed_base)
            panels$lost_cases <- sum(lost & g == 1)
            panels$lost_controls <- sum(lost & g == 0)
            panels$weight_retained <- if (base_weight > 0) sum(weight)/base_weight else NA_real_
        }
        out <- list(panels = panels, blocks = blocks, probes = probes)
        if (observed)
            out <- c(out, observed_panel(A, g, b, cases, size, scale, panels, probes))
        if (!is.null(exact_limit))
            out$exact <- exact_panel(A / scale, b, cases, size, exact_limit,
                                     panels, probes, out$score_panel)
        out
    })
    bind <- function(name) do.call(rbind, lapply(rows, "[[", name))
    support <- structure(list(panels = bind("panels"), blocks = bind("blocks"),
                              probes = bind("probes")), class = "antibodyome_support")
    scores <- if (observed)
        structure(list(panels = bind("score_panel"), probes = bind("score_probes")),
                  class = "antibodyome_scores")
    exact <- if (!is.null(exact_limit)) exact_family(bind("exact"))
    list(support = support, scores = scores, exact = exact)
}

#' @export
print.antibodyome_support <- function(x, ...) {
    d <- x$panels
    cat("Panel support (", d$measure[1], ", ", d$condition[1], ")\n", sep = "")
    print(d[c("set", "matched", "n_probes", "n_varying", "n_overlap", "status")],
          row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_support <- function(x, ...) {
    check_plotting()
    d <- x$panels
    num <- c(d$matched, d$n_overlap, d$n_varying)
    den <- c(d$requested, d$n, d$n_probes)
    tab <- data.frame(panel = factor(rep(d$set, 3), levels = rev(d$set)),
                      metric = rep(c("Matched symbols", "Sera in mixed blocks",
                                     "Varying probes"), each = nrow(d)),
                      fraction = ifelse(den > 0, num / den, NA_real_),
                      label = ifelse(den > 0, paste0(num, "/", den), "-"))
    ggplot2::ggplot(tab, ggplot2::aes(.data$metric, .data$panel)) +
        ggplot2::geom_tile(ggplot2::aes(fill = .data$fraction), colour = "white") +
        ggplot2::geom_text(ggplot2::aes(label = .data$label,
            colour = ifelse(!is.na(.data$fraction) & .data$fraction > .55, "white", "#163552"))) +
        ggplot2::scale_colour_identity() +
        ggplot2::scale_fill_gradient(low = "#F0F5F7", high = "#006859",
                                     na.value = "#EEEEEE", limits = c(0, 1), guide = "none") +
        ggplot2::labs(title = "Panel support",
                      subtitle = paste(d$measure[1], d$condition[1], sep = " / "),
                      x = NULL, y = NULL) + repertoire_theme()
}
