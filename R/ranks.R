#' Rank the relative signal of probes within each serum
#'
#' @inheritParams validate_data
#' @param samples Optional sample IDs or a logical mask.
#' @details Supply complete nonnegative linear weights with a meaningful zero.
#'   Each sample needs positive total weight. Equal weights retain input
#'   order. Repeated probes are separate. Curves with the same shape can
#'   correspond to different targets. Use [repertoire_composition()] for
#'   target identities in thresholded data.
#' @return A data frame of probe IDs, antigen symbols, rank, relative signal
#'   and cumulative fraction, with a ggplot2 plot method.
#' @examples
#' y <- rbind(a = c(A = 1, B = 3), b = c(A = 2, B = 2))
#' rank_abundance(antibodyome(y, scale = "linear"))
#' @export
rank_abundance <- function(x, samples = NULL) {
    validate_data(x)
    ids <- select_ids(samples, rownames(x$intensities))
    y <- x$intensities[ids, , drop = FALSE]
    if (x$scale != "linear" || anyNA(y) || any(y < 0))
        stop("Rank abundance requires complete nonnegative linear weights.")
    if (any(rowSums(y > 0) == 0))
        stop("Each selected serum must have positive total weight.")
    tab <- do.call(rbind, lapply(ids, function(id) {
        idx <- order(y[id, ], decreasing = TRUE, method = "radix")
        z <- y[id, idx] / max(y[id, ])
        p <- z / sum(z)
        data.frame(sample_id = id, probe_id = colnames(y)[idx],
                   symbol = x$annotation$symbol[idx], rank = seq_along(idx),
                   fraction = p, cumulative = cumsum(p), row.names = NULL)
    }))
    class(tab) <- c("antibodyome_ranks", "data.frame")
    tab
}

#' @export
plot.antibodyome_ranks <- function(x, ...) {
    check_plotting()
    ggplot2::ggplot(as.data.frame(x), ggplot2::aes(.data$rank, .data$fraction,
                                                    colour = .data$sample_id)) +
        ggplot2::geom_line(linewidth = 0.8) +
        ggplot2::labs(title = "Rank abundance", x = "Probe rank within serum",
                      y = "Fraction of total signal") +
        repertoire_theme()
}
