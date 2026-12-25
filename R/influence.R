#' Assess sensitivity to deleting one serum or one group of sera
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @param unit Optional metadata column name or vector of identifiers.
#'   Remove all rows with the same identifier together. By default
#'   remove one row at a time. Use subject IDs for repeated measures.
#' @details The supplied intensities, annotations and panel definitions stay
#'   fixed. Any earlier normalization is held fixed too. Each deletion refits
#'   the full-cohort reference, calls or fractional ranks, weights and
#'   outside-count strata if requested. This can change which remaining
#'   sera contribute. The function does not draw permutations, refit earlier
#'   normalization, exclude influential sera or choose panels.
#'
#'   To compare panels after a change in sample size, use the signed mean
#'   of the per-probe contrasts and their root mean square (RMS). For
#'   p matched probes, RMS equals sqrt(SKAT / p) divided by the sum of
#'   block weights. Both summaries use the units of [panel_scores()].
#'   RMS is unsigned and can be positive from sampling variation alone.
#'   The range of refitted estimates is a sensitivity diagnostic, not a
#'   confidence interval. Examine changes in overlap alongside the estimates.
#' @return A list with two tables.
#' * `panels` contains the full-sample estimates, number of attempted and
#'   available deletions, maximum absolute changes and counts of strict
#'   sign reversals of the mean. A zero contrast has no sign.
#' * `deletions` contains one row per panel and unit. The `index` column
#'   links plot positions to the omitted unit IDs. Changes are refitted
#'   minus original. Missing estimates are retained with a status code from
#'   [panel_support()] or `too_few_sera`, `one_group` or `zero_spread`.
#'   A new estimate can become available even when the original comparison
#'   was unsupported. Its change remains missing.
#'
#'   Use `plot(result, set = "name", metric = "mean")` or `metric = "rms"`
#'   for a ggplot2 chart. Units are ordered by first appearance in the data.
#' @examples
#' x <- simulate_antibodyome(n = 40, p = 50, effect = 1)
#' d <- panel_influence(x, list(first = paste0("P", 1:5)), "group", "batch",
#'                      measure = "ranks", unit = "batch")
#' d$panels
#' d$deletions
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(d)
#' @export
panel_influence <- function(x, sets, group, strata = NULL,
                            condition = c("marginal", "outside"),
                            threshold = 3, measure = c("calls", "ranks"), unit = NULL) {
    validate_data(x)
    condition <- match.arg(condition)
    measure <- match.arg(measure)
    threshold_given <- !missing(threshold)
    g <- inspection_group(x, group)
    strata <- if (is.null(strata)) rep("all", length(g)) else metadata_value(x, strata)
    ids <- if (is.null(unit)) rownames(x$intensities) else qc_labels(x, unit)
    units <- unique(ids)
    if (length(units) < 2L) stop("Supply at least two distinct deletion units.")
    fit <- function(data, y, block) {
        d <- panel_details(data, sets, y, block, condition, threshold, measure,
                           threshold_given = threshold_given)$scores$panels
        d$mean <- d$delta_per_probe
        d$rms <- sqrt(d$skat / d$n_probes) / d$weight
        d
    }
    full <- fit(x, g, strata)
    one <- function(index) {
        id <- units[index]
        keep <- ids != id
        n <- sum(keep)
        unavailable <- function(code)
            data.frame(status = rep(code, nrow(full)), n_overlap = NA_integer_,
                       n_varying = NA_integer_, mean = NA_real_, rms = NA_real_)
        if (n < 3L) {
            d <- unavailable("too_few_sera")
        } else if (length(unique(g[keep])) < 2L) {
            d <- unavailable("one_group")
        } else {
            reduced <- subset(x, samples = keep)
            # The thresholding rule needs at least one positive MAD for
            # the floor. Only this specific degeneracy is recoverable.
            d <- tryCatch(fit(reduced, g[keep], strata[keep]), error = function(e) {
                if (measure == "calls" &&
                    all(apply(reduced$intensities, 2L, stats::mad) == 0))
                    return(unavailable("zero_spread"))
                stop(e)
            })
        }
        data.frame(set = full$set, index = index, unit = id, removed = sum(!keep), remaining = n,
                   status = d$status, n_overlap = d$n_overlap, n_varying = d$n_varying,
                   mean = d$mean, rms = d$rms, change_mean = d$mean - full$mean,
                   change_rms = d$rms - full$rms, sign_reversal = d$mean * full$mean < 0,
                   row.names = NULL)
    }
    deletions <- do.call(rbind, lapply(seq_along(units), one))
    by_panel <- split(deletions, factor(deletions$set, levels = full$set))
    maximum <- function(v) if (any(is.finite(v))) max(abs(v), na.rm = TRUE) else NA_real_
    metrics <- do.call(rbind, unname(lapply(by_panel, function(d) {
        data.frame(attempted = nrow(d), available = sum(is.finite(d$mean)),
                   max_abs_change_mean = maximum(d$change_mean),
                   max_abs_change_rms = maximum(d$change_rms),
                   sign_reversals = if (all(is.na(d$sign_reversal))) NA_integer_ else
                       sum(d$sign_reversal, na.rm = TRUE))
    })))
    fields <- c("set","measure","condition","threshold","status","n_probes","n_overlap",
                "n_varying","mean","rms")
    structure(list(panels = cbind(full[fields], metrics), deletions = deletions),
              class = "antibodyome_influence")
}

#' @export
print.antibodyome_influence <- function(x, ...) {
    d <- x$panels
    cat("Deletion sensitivity (", d$measure[1], ", ", d$condition[1], ")\n", sep = "")
    print(d[c("set","attempted","available","max_abs_change_mean","max_abs_change_rms",
              "sign_reversals")], row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_influence <- function(x, set = NULL, metric = c("mean", "rms"), ...) {
    check_plotting()
    metric <- match.arg(metric)
    if (is.null(set) && nrow(x$panels) == 1L) set <- x$panels$set
    if (!is.character(set) || length(set) != 1L || !set %in% x$panels$set)
        stop("Specify one panel name with set.")
    d <- x$deletions[x$deletions$set == set, ]
    ref <- x$panels[x$panels$set == set, metric]
    d$value <- d[[metric]]
    ok <- is.finite(d$value)
    if (!any(ok)) stop("No available deletion estimates for this panel.")
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$index, .data$value)) +
        ggplot2::geom_point(data = d[ok, ], colour = "#166D74", size = 2.4) +
        ggplot2::labs(title = set, x = "Omitted unit",
                      y = if (metric == "mean") "Mean probe contrast" else "RMS probe contrast",
                      subtitle = if (is.finite(ref)) "Dashed line shows the full cohort" else
                          "Full cohort estimate unavailable") + repertoire_theme()
    if (is.finite(ref))
        p <- p + ggplot2::geom_hline(yintercept = ref, linetype = 2, colour = "#465964")
    if (any(!ok))
        p <- p + ggplot2::geom_rug(data = d[!ok, ], ggplot2::aes(x = .data$index),
                                   inherit.aes = FALSE, sides = "b", colour = "#AC4920") +
            ggplot2::labs(caption = "Orange ticks mark unavailable estimates")
    if (nrow(d) <= 12L)
        p <- p + ggplot2::scale_x_continuous(breaks = d$index, labels = d$unit)
    else p <- p + ggplot2::labs(x = "Omitted unit in order of first appearance")
    p
}
