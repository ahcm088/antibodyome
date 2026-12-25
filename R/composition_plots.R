# ggplot2 resolves the data pronoun only when rendering the plot.
utils::globalVariables(".data")

check_plotting <- function() {
    if (!requireNamespace("ggplot2", quietly = TRUE))
        stop("Install ggplot2 to draw this figure.")
}

repertoire_theme <- function() {
    ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                       plot.title = ggplot2::element_text(face = "bold", colour = "#163552"),
                       legend.position = "bottom", legend.title = ggplot2::element_blank())
}

#' Plot repertoire composition, coverage and ordination
#'
#' @param x Result of [repertoire_composition()] or [repertoire_ordination()].
#' @param type Expected accumulation at common sample sizes, group
#'   prevalence heatmap, exact intersections or ranked prevalence.
#' @param top Maximum number of positive targets (prevalence) or observed
#'   patterns (sharing). Sorting uses pooled counts and does not test effects.
#' @inheritParams repertoire_accumulation
#' @param ... Reserved for future use.
#' @return A customizable ggplot2 object. Intersections count targets observed
#'   in exactly the marked groups. Rank curves sort each group independently.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     d <- repertoire_composition(simulate_antibodyome(), "group", threshold = 1.5)
#'     plot(d, type = "sharing")
#' }
#' @export
plot.antibodyome_composition <- function(x, type = c("accumulation", "prevalence",
                                                    "sharing", "rank"), top = 15L,
                                         common = TRUE, ...) {
    check_plotting()
    type <- match.arg(type)
    if (!is.numeric(top) || length(top) != 1L || !is.finite(top) ||
        top < 1 || top != floor(top)) stop("top must be a positive integer.")
    groups <- rownames(x$counts)
    unit <- if (x$unit == "probe") "probes" else "symbols"
    if (type == "accumulation") {
        tab <- repertoire_accumulation(x, common)
        breaks <- pretty(range(tab$samples), n = 6)
        breaks <- unique(c(round(breaks), min(x$sizes), max(tab$samples)))
        breaks <- sort(breaks[breaks >= 0 & breaks <= max(tab$samples)])
        p <- ggplot2::ggplot(tab, ggplot2::aes(.data$samples, .data$expected,
                                             colour = .data$group)) +
            ggplot2::geom_line(linewidth = 1) +
            ggplot2::scale_x_continuous(breaks = breaks) +
            ggplot2::labs(title = "Target accumulation", x = "Sera sampled",
                          y = paste("Expected distinct", unit))
        if (length(groups) <= 6L) p <- p + ggplot2::aes(linetype = .data$group)
        if (!common && length(unique(x$sizes)) > 1L)
            p <- p + ggplot2::geom_vline(xintercept = min(x$sizes), linetype = 3,
                                         colour = "#516478") +
                ggplot2::labs(subtitle = "Dotted line marks the smallest group size")
    } else if (type == "rank") {
        tab <- do.call(rbind, lapply(groups, function(g) {
            idx <- order(-x$prevalence[g, ])
            data.frame(group = g, rank = seq_along(idx),
                       target = colnames(x$counts)[idx],
                       prevalence = unname(x$prevalence[g, idx]))
        }))
        p <- ggplot2::ggplot(tab, ggplot2::aes(.data$rank, .data$prevalence,
                                             colour = .data$group)) +
            ggplot2::geom_step(linewidth = 0.9) +
            ggplot2::labs(title = "Ranked prevalence", x = "Rank within group",
                          y = "Fraction of sera")
    } else if (type == "prevalence") {
        keep <- order(-x$targets$positive, x$targets$target)
        keep <- utils::head(keep[x$targets$positive[keep] > 0], top)
        if (!length(keep)) stop("No observed targets.")
        ids <- colnames(x$counts)[keep]
        tab <- data.frame(group = factor(rep(groups, length(ids)), levels = groups),
                          target = factor(rep(ids, each = length(groups)), levels = rev(ids)),
                          value = as.vector(x$prevalence[, keep, drop = FALSE]))
        p <- ggplot2::ggplot(tab, ggplot2::aes(.data$group, .data$target)) +
            ggplot2::geom_tile(ggplot2::aes(fill = .data$value), colour = "white") +
            ggplot2::scale_fill_gradient(low = "#F0F5F7", high = "#006859",
                                         limits = c(0, 1), breaks = c(0, 0.5, 1)) +
            ggplot2::labs(title = "Target prevalence", subtitle = "Fraction of sera",
                          x = NULL, y = NULL)
        if (nrow(tab) <= 60L)
            p <- p + ggplot2::geom_text(ggplot2::aes(
                label = sprintf("%.1f%%", 100 * .data$value),
                colour = ifelse(.data$value > 0.55, "white", "#163552"))) +
                ggplot2::scale_colour_identity()
    } else {
        freq <- sort(table(x$targets$pattern[x$targets$n_groups > 0]), decreasing = TRUE)
        if (!length(freq)) stop("No observed targets.")
        freq <- utils::head(freq, top)
        bits <- strsplit(names(freq), "", fixed = TRUE)
        dots <- data.frame(row = rep(rev(seq_along(freq)), each = length(groups)),
                           col = rep(seq_along(groups), length(freq)),
                           present = unlist(bits) == "1")
        origin <- length(groups) + 0.8
        bar <- data.frame(row = rev(seq_along(freq)), n = as.numeric(freq),
                          end = origin + length(groups) * as.numeric(freq)/max(freq))
        p <- ggplot2::ggplot(bar) +
            ggplot2::geom_point(ggplot2::aes(.data$col, .data$row, colour = .data$present),
                                data = dots, size = 3) +
            ggplot2::scale_colour_manual(values = c("FALSE" = "#D9E3E9", "TRUE" = "#163552"),
                                         guide = "none") +
            ggplot2::geom_segment(ggplot2::aes(xend = .data$end, y = .data$row, yend = .data$row),
                                  x = origin, colour = "#157D71", linewidth = 3) +
            ggplot2::geom_text(ggplot2::aes(.data$end, .data$row, label = .data$n),
                               hjust = -0.4) +
            ggplot2::scale_x_continuous(breaks = seq_along(groups), labels = groups,
                                        expand = ggplot2::expansion(mult = c(.08, .2))) +
            ggplot2::scale_y_continuous(breaks = NULL) +
            ggplot2::labs(title = "Exact intersections", x = NULL, y = NULL,
                          subtitle = paste("Dark dots mark groups sharing the counted", unit))
    }
    if (type %in% c("accumulation", "rank") && length(groups) == 2L)
        p <- p + ggplot2::scale_colour_manual(values = c("#126B72", "#BA502A"))
    p + repertoire_theme()
}

#' @rdname plot.antibodyome_composition
#' @export
plot.antibodyome_ordination <- function(x, ...) {
    check_plotting()
    if (length(x$fraction) < 2L) stop("Only one positive axis is available.")
    labels <- sprintf("Axis %d (%.1f%%)", 1:2, 100 * x$fraction)
    subtitle <- if (x$method == "PCA") "Centred log intensities" else
        sprintf("%s | positive spectrum | negative mass %.1f%%",
                x$distance, 100 * x$negative_fraction)
    ggplot2::ggplot(x$coordinates, ggplot2::aes(.data$axis1, .data$axis2,
                                                colour = .data$group)) +
        ggplot2::geom_point(size = 2.5, alpha = .8) +
        ggplot2::coord_equal() +
        ggplot2::labs(title = x$method, subtitle = subtitle, x = labels[1], y = labels[2]) +
        repertoire_theme()
}
