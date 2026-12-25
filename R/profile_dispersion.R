#' Inspect the spread of relative profiles within groups and blocks
#'
#' @inheritParams validate_data
#' @inheritParams blocked_test
#' @details Use the same log-scale experiment, sets and block definitions
#'   as in [profile_test()]. Within each serum, subtract the panel mean.
#'   For each group in each block, compute the sample variance across sera
#'   for each centred probe. Report the square root of the average of those
#'   variances (RMS standard deviation) in the original log units.
#'
#'   The panel summary uses only blocks with at least two sera in each
#'   group. First average the variances with the same weights for both
#'   groups (cases times controls divided by block size), then take the
#'   square root. Compare the block estimates before using the summary.
#'   Equal average spread cannot establish exchangeability or equality of
#'   covariance matrices. This is a descriptive diagnostic. Do not use it
#'   as a significance test or to choose a metric after seeing group labels.
#' @return An object with two data frames.
#' * `blocks` contains group sizes, weights and RMS standard deviations
#'   per panel and block. A group with fewer than two sera has missing
#'   spread. Panels with fewer than two matched probes are unavailable.
#' * `panels` reports comparable blocks, total mixed blocks, fraction of
#'   mixed-block weight used, both RMS standard deviations and their ratio
#'   (case divided by control). Ratios are missing for zero control spread.
#'
#'   Use `plot(result, set = "name")` for a ggplot2 comparison by block.
#' @examples
#' x <- simulate_antibodyome(n = 40, p = 30)
#' d <- profile_dispersion(x, list(first = paste0("P", 1:8)), "group", "batch")
#' d$panels
#' d$blocks
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(d)
#' @export
profile_dispersion <- function(x, sets, group, strata = NULL) {
    validate_data(x)
    Y <- x$intensities
    if (x$scale != "log" || anyNA(Y)) stop("Supply complete log-scale measurements.")
    g <- inspection_group(x, group)
    strata <- if (is.null(strata)) rep("all", nrow(Y)) else metadata_value(x, strata)
    if (anyNA(strata)) stop("Missing block assignments.")
    if (is.null(sets)) stop("Supply a named list of sets.")
    coverage <- panel_coverage(x$annotation$symbol, sets)
    b <- match(strata, unique(strata))
    ix <- split(seq_len(nrow(Y)), b)
    size <- lengths(ix)
    a <- tabulate(b[g == 1], nbins = length(size))
    w <- as.numeric(a) * (size-a)/size
    rows <- lapply(seq_along(sets), function(i) {
        X <- Y[, x$annotation$symbol %in% sets[[i]], drop = FALSE]
        p <- ncol(X)
        variance <- function(index) {
            n <- length(index)
            if (n < 2L || p < 2L) return(NA_real_)
            M <- X[index, , drop = FALSE]
            R <- sweep(M, 2, M[1,], "-")
            R <- R - rowMeans(R)
            R <- sweep(R, 2, colMeans(R), "-")
            if (max(abs(R)) <= 32 * .Machine$double.eps * max(abs(M))) return(0)
            ans <- sum(R^2)/(p * as.numeric(n-1L))
            if (!is.finite(ans)) stop("Non-finite profile spread.")
            ans
        }
        v0 <- vapply(ix, function(j) variance(j[g[j] == 0]), numeric(1))
        v1 <- vapply(ix, function(j) variance(j[g[j] == 1]), numeric(1))
        ok <- is.finite(v0) & is.finite(v1)
        pooled <- function(v) {
            if (!any(ok)) return(NA_real_)
            sqrt(stats::weighted.mean(v[ok],w[ok]))
        }
        control <- pooled(v0)
        case <- pooled(v1)
        status <- if (p < 2L) "too_few_probes" else if (!any(w > 0)) "no_overlap" else
            if (!any(ok)) "insufficient_replication" else
            if (any(w > 0 & !ok)) "partial" else "available"
        panels <- data.frame(set = names(sets)[i], n_probes = coverage$probes[i],
            mixed_blocks = sum(w > 0), compared_blocks = sum(ok),
            weight_fraction = if (sum(w) > 0 && p >= 2L) sum(w[ok])/sum(w) else NA_real_,
            control_sd = control, case_sd = case,
            sd_ratio = if (is.finite(control) && control > 0) case/control else NA_real_,
            status = status, row.names = NULL)
        blocks <- data.frame(set = names(sets)[i], block = as.character(unique(strata)),
            controls = size-a, cases = a, weight = w, control_sd = sqrt(v0),
            case_sd = sqrt(v1), comparable = ok, row.names = NULL)
        list(panels = panels, blocks = blocks)
    })
    structure(list(panels = do.call(rbind,lapply(rows,"[[","panels")),
                   blocks = do.call(rbind,lapply(rows,"[[","blocks"))),
              class = "antibodyome_dispersion")
}

#' @export
print.antibodyome_dispersion <- function(x, ...) {
    cat("Relative profile spread within groups\n")
    print(x$panels, row.names = FALSE)
    invisible(x)
}

#' @export
plot.antibodyome_dispersion <- function(x, set = NULL, ...) {
    check_plotting()
    if (is.null(set) && nrow(x$panels) == 1L) set <- x$panels$set
    if (!is.character(set) || length(set) != 1L || !set %in% x$panels$set)
        stop("Specify one panel name with set.")
    d <- x$blocks[x$blocks$set == set, ]
    if (!any(is.finite(c(d$control_sd, d$case_sd)))) stop("No estimable spread.")
    d$block <- factor(d$block, levels = rev(d$block))
    points <- data.frame(block = d$block, spread = c(d$control_sd, d$case_sd),
                         group = rep(c("Controls","Cases"), each = nrow(d)))
    ggplot2::ggplot(d, ggplot2::aes(y = .data$block)) +
        ggplot2::geom_segment(data = d[d$comparable, , drop = FALSE],
            ggplot2::aes(x = .data$control_sd, xend = .data$case_sd, yend = .data$block),
            colour = "#95A7B7", linewidth = 1) +
        ggplot2::geom_point(data = points[is.finite(points$spread), ],
            ggplot2::aes(x = .data$spread, colour = .data$group, shape = .data$group),
            size = 3.3, stroke = 1.2) +
        ggplot2::scale_colour_manual(values = c(Controls = "#166D74", Cases = "#AC4920")) +
        ggplot2::scale_shape_manual(values = c(Controls = 1, Cases = 3)) +
        ggplot2::scale_y_discrete(drop = FALSE) +
        ggplot2::expand_limits(x = 0) +
        ggplot2::labs(title = set, subtitle = "A group needs at least two sera for a point",
                      x = "RMS standard deviation of centred log intensities", y = "Block") +
        repertoire_theme()
}
