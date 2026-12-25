#' Process an array without discarding the original measurements
#'
#' @inheritParams validate_data
#' @param method One of "none" (default), "median", "reference" or "quantile".
#' @param reference Unique probe IDs of prespecified stable technical controls.
#'   Required only for the reference method.
#' @param log2_offset Optional finite nonnegative offset. For linear input
#'   this requests log2(intensity + offset), before normalization.
#' @details Normalization requires complete log-scale measurements. Median
#'   and reference methods subtract the sample median over all probes or the
#'   specified controls and add the median of those sample medians. Quantile
#'   normalization replaces each order statistic by its mean across samples,
#'   averaging tied positions. These procedures may remove genuine shifts.
#'   No method uses clinical labels. Keep the original cohort for a new fit.
#' @return A new experiment with updated intensities and history. After a
#'   transformation, original holds the input intensities and scale.
#' @examples
#' x <- simulate_antibodyome()
#' z <- normalize_array(x, "median")
#' identical(z$original$intensities, x$intensities)
#' @export
normalize_array <- function(x, method = c("none", "median", "reference", "quantile"),
                            reference = NULL, log2_offset = NULL) {
    validate_data(x)
    method <- match.arg(method)
    if (method != "reference" && !is.null(reference))
        stop("Only the reference method accepts reference probes.")
    if (method == "none" && is.null(log2_offset)) return(x)
    y <- x$intensities
    if (anyNA(y)) stop("Incomplete measurements. Inspect quality_control() first.")
    if (is.null(x$original))
        x$original <- list(intensities = y, scale = x$scale)
    if (!is.null(log2_offset)) {
        if (x$scale != "linear" || !is.numeric(log2_offset) ||
            length(log2_offset) != 1L || !is.finite(log2_offset) || log2_offset < 0)
            stop("log2_offset requires linear input and a nonnegative finite offset.")
        if (any(y + log2_offset <= 0)) stop("Values plus offset must be positive.")
        y <- log2(y + log2_offset)
        x$scale <- "log"
    }
    if (x$scale != "log") stop("Normalization requires log-scale measurements.")
    step <- list(action = "normalize", method = method, log2_offset = log2_offset,
                 samples = rownames(y), probes = colnames(y))
    if (method %in% c("median", "reference")) {
        ids <- colnames(y)
        if (method == "reference") {
            check_ids(reference, "reference")
            ids <- select_ids(reference, ids)
            step$reference <- ids
        }
        med <- apply(y[, ids, drop = FALSE], 1L, stats::median)
        step$shift <- stats::median(med) - med
        y <- sweep(y, 1L, step$shift, "+")
    } else if (method == "quantile") {
        ordered <- vapply(seq_len(nrow(y)), function(i) sort.int(y[i, ]),
                          numeric(ncol(y)))
        target <- rowMeans(matrix(ordered, nrow = ncol(y)))
        step$target <- target
        for (i in seq_len(nrow(y))) {
            idx <- order(y[i, ])
            runs <- rle(unname(y[i, idx]))$lengths
            if (any(runs > 1L)) {
                groups <- rep.int(seq_along(runs), runs)
                y[i, idx] <- stats::ave(target, groups, FUN = mean)
            } else {
                y[i, idx] <- target
            }
        }
    }
    x$intensities <- y
    x$history <- c(x$history, list(step))
    validate_data(x)
    x
}

#' Compare sample levels and panel means across normalizations
#'
#' @inheritParams validate_data
#' @inheritParams normalize_array
#' @param probes Unique probe IDs for the panel of interest.
#' @param group Binary group or metadata column, coded as in [blocked_test()].
#' @return One row per method with the case minus control difference in mean
#'   sample medians (global) and mean panel intensities (panel), plus the MAD
#'   of sample medians. Includes the reference method if reference is supplied.
#'   Contrasts are unadjusted sensitivity diagnostics, even with confounding.
#'   They do not select a method for subsequent inference.
#' @examples
#' x <- simulate_antibodyome(effect = 1)
#' compare_normalizations(x, c("P1", "P2"), "group")
#' @export
compare_normalizations <- function(x, probes, group, reference = NULL) {
    validate_data(x)
    check_ids(probes, "probes")
    probes <- select_ids(probes, colnames(x$intensities))
    if (x$scale != "log" || anyNA(x$intensities))
        stop("Supply complete log-scale measurements.")
    g <- inspection_group(x, group)
    methods <- c("none", "median", "quantile", if (!is.null(reference)) "reference")
    delta <- function(z) mean(z[g == 1]) - mean(z[g == 0])
    do.call(rbind, lapply(methods, function(m) {
        z <- normalize_array(x, m, reference = if (m == "reference") reference)
        y <- z$intensities
        med <- apply(y, 1L, stats::median)
        data.frame(method = m, global = delta(med),
                   panel = delta(rowMeans(y[, probes, drop = FALSE])),
                   mad_level = stats::mad(med))
    }))
}
