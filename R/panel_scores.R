#' Describe the contributions of individual probes to burden and SKAT
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @details For a panel with p matched probes, let U be the vector of
#'   cross-products of transformed measurements with group labels centred
#'   within blocks. Each U divided by the sum of the mixed block weights
#'   gives a case-minus-control contrast. See [panel_support()] for the
#'   weights. With outside conditioning they may differ across panels.
#'   Repeated probes for the same symbol contribute separately.
#'
#'   Burden squares the sum of U. SKAT sums the squares of U. The latter
#'   splits exactly into the squared projection on the constant vector
#'   (burden divided by p) and the sum of squared deviations from mean(U).
#'   Opposite signs can cancel in burden. Unequal magnitudes, sampling
#'   noise, correlations and duplicated probes can all affect this split.
#'   Dispersion alone does not establish heterogeneous biological effects.
#'   No probe-level tests, permutations or model selection are performed.
#'
#' @return A list of two tables. [test_panels()] also returns this object
#'   for each requested measurement.
#' * `panels` reports the signed total contrast (`delta`), its average per
#'   probe, observed burden and SKAT, and the `mean_component` and
#'   `dispersion_component` of SKAT. `mean_fraction` divides the former
#'   by SKAT. All matched probes enter the denominator p, including fixed
#'   probes. Unavailable contrasts have missing statistics.
#' * `probes` reports each signed `score`, `delta`, squared score
#'   (`skat_contribution`) and `skat_fraction`. Fractions are missing
#'   when SKAT is zero. Units for delta are probability differences for
#'   calls and differences of fractional ranks for ranks.
#'
#'   Use `plot(result, set = "name")` for a ggplot2 chart of the signed
#'   contrasts. Point size represents the share of SKAT. The plot shows
#'   all probes in the selected set, including zero contributions.
#' @examples
#' x <- simulate_antibodyome(n = 40, p = 50, effect = 1)
#' sets <- list(first = paste0("P", 1:5), second = paste0("P", 6:10))
#' d <- panel_scores(x, sets, "group", "batch", measure = "ranks")
#' d$panels
#' d$probes
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(d, set = "first")
#' @export
panel_scores <- function(x, sets, group, strata = NULL,
                         condition = c("marginal", "outside"),
                         threshold = 3, measure = c("calls", "ranks")) {
    panel_details(x, sets, group, strata, condition, threshold, measure,
                  threshold_given = !missing(threshold))$scores
}

observed_panel <- function(A, g, b, cases, size, scale, panels, probes) {
    p <- ncol(A)
    score <- rep(NA_real_, p)
    delta <- burden <- skat <- common <- dispersion <- NA_real_
    if (p > 0L && panels$n_overlap > 0L) {
        # Integer counts or twice the midranks keep the subtraction exact
        # for ordinary array sizes. Single-group blocks cancel identically.
        all_sum <- rowsum(A, b, reorder = FALSE)
        case_sum <- rowsum(A * as.numeric(g), b, reorder = FALSE)
        by_block <- (case_sum * size - all_sum * as.numeric(cases)) / size / scale
        score <- unname(colSums(by_block))
        # Avoid assigning a share of SKAT to numerical cancellation.
        tol <- 8 * .Machine$double.eps
        score[abs(score) <= tol * colSums(abs(by_block))] <- 0
        total <- sum(score)
        if (abs(total) <= tol * sum(abs(score))) total <- 0
        delta <- total / panels$weight
        burden <- total^2
        skat <- sum(score^2)
        common <- burden / p
        dispersion <- sum((score - total/p)^2)
    }
    denom <- if (is.finite(skat) && skat > 0) skat else NA_real_
    probes$score <- score
    probes$delta <- score / panels$weight
    probes$skat_contribution <- score^2
    probes$skat_fraction <- score^2 / denom
    fields <- c("set", "measure", "condition", "threshold", "n_probes", "n_varying",
                "n_overlap", "weight", "status")
    summary <- data.frame(panels[fields], delta = delta, delta_per_probe = delta / p,
                          burden = burden, skat = skat, mean_component = common,
                          dispersion_component = dispersion, mean_fraction = common / denom)
    list(score_panel = summary, score_probes = probes)
}

#' @export
print.antibodyome_scores <- function(x, ...) {
    d <- x$panels
    cat("Observed scores (", d$measure[1], ", ", d$condition[1], ")\n", sep = "")
    print(d[c("set", "status", "delta", "burden", "skat", "mean_fraction")],
          row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_scores <- function(x, set = NULL, ...) {
    check_plotting()
    keys <- x$panels$set
    if (is.null(set) && length(keys) == 1L) set <- keys[1]
    if (!is.character(set) || length(set) != 1L || !set %in% keys)
        stop("Specify one panel name with set.")
    panel <- x$panels[x$panels$set == set, ]
    if (is.na(panel$skat)) stop("Unavailable panel: ", panel$status)
    d <- x$probes[x$probes$set == set, ]
    d$probe <- factor(d$probe_id, levels = rev(d$probe_id))
    d$direction <- ifelse(d$delta > 0, "Higher in cases",
                          ifelse(d$delta < 0, "Higher in controls", "Equal"))
    unit <- if (panel$measure == "calls") "positivity" else "fractional rank"
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$delta, .data$probe)) +
        ggplot2::geom_vline(xintercept = 0, colour = "#81919C") +
        ggplot2::geom_segment(ggplot2::aes(xend = 0, yend = .data$probe,
                                           colour = .data$direction), linewidth = .7) +
        ggplot2::scale_colour_manual(values = c("Higher in cases" = "#AC4920",
                                               "Higher in controls" = "#166D74",
                                               "Equal" = "#65737D")) +
        ggplot2::labs(title = set, x = paste("Case minus control", unit), y = NULL,
                      subtitle = if (panel$skat > 0) "Point size shows the share of SKAT" else
                          "All observed probe scores are zero") +
        repertoire_theme()
    if (panel$skat > 0)
        p + ggplot2::geom_point(ggplot2::aes(size = .data$skat_fraction,
                                             colour = .data$direction)) +
            ggplot2::scale_size_continuous(limits = c(0, 1), range = c(1.8, 6), guide = "none")
    else p + ggplot2::geom_point(colour = "#65737D", size = 2)
}
