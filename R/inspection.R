metadata_value <- function(x, value) {
    if (is.character(value) && length(value) == 1L) {
        if (is.na(value) || !value %in% names(x$metadata))
            stop("Unknown metadata column: ", value)
        value <- x$metadata[[value]]
    }
    if (!is.null(value) && (!is.atomic(value) || !is.null(dim(value)) ||
                            length(value) != nrow(x$intensities)))
        stop("Expected one value per sample.")
    value
}

inspection_group <- function(x, group) {
    group <- metadata_value(x, group)
    if (is.character(group))
        stop("Use 0/1, logical or a factor with the case level second.")
    g <- resolve_group(group, nrow(x$intensities))
    if (length(unique(g)) != 2L) stop("Both groups must be observed.")
    g
}

#' Inspect observed intensities and support for within-block comparisons
#'
#' @inheritParams validate_data
#' @param group Optional binary group vector or metadata column name.
#' @param strata Optional block vector or metadata column name. Requires group.
#' @param saturation Optional upper measurement limit on the input scale.
#' @param batch,run_order,replicates Optional metadata columns or vectors of
#'   technical batch, numeric processing order and technical replicate IDs.
#'   Give singletons distinct IDs. Do not group biological replicates.
#' @param sets Optional named list of antigen symbol vectors.
#' @return A list of sample and probe summaries, and optionally a block table.
#'   Medians and MADs use observed values only. A probe is constant when at
#'   least two measured values are identical and none differ. Mixed blocks
#'   contain both groups. Their presence alone cannot establish exchangeability.
#'   No samples or probes are removed. level_z uses the cohort median and
#'   MAD of sample medians. It is undefined for zero MAD. Additional tables
#'   summarize batches (including group support and Spearman correlation
#'   of sample median with order), pairwise replicate agreement on observed
#'   probes and set coverage by unique symbols. Correlations require three
#'   complete pairs and variation in both vectors. These are diagnostics,
#'   not tests of independence or automated exclusion rules.
#'   Plot the sample medians against processing order or input row number.
#'   Use plot(qc, type = "missing") for the fraction of missing probes.
#' @examples
#' x <- simulate_antibodyome()
#' qc <- quality_control(x, "group", "batch")
#' qc$blocks
#' head(qc$probes)
#' plot(qc)
#' @export
quality_control <- function(x, group = NULL, strata = NULL, saturation = NULL,
                            batch = NULL, run_order = NULL, replicates = NULL,
                            sets = NULL) {
    validate_data(x)
    y <- x$intensities
    if (!is.null(saturation) && (!is.numeric(saturation) ||
        length(saturation) != 1L || !is.finite(saturation)))
        stop("saturation must be a finite number.")
    describe <- function(margin) {
        tab <- data.frame(observed = apply(!is.na(y), margin, sum),
                          missing = apply(is.na(y), margin, sum),
                          median = apply(y, margin, stats::median, na.rm = TRUE),
                          mad = apply(y, margin, stats::mad, na.rm = TRUE))
        if (!is.null(saturation))
            tab$saturated <- apply(y >= saturation, margin, sum, na.rm = TRUE)
        tab
    }
    samples <- data.frame(sample_id = rownames(y), describe(1L))
    spread <- stats::mad(samples$median, na.rm = TRUE)
    samples$level_z <- if (is.finite(spread) && spread > 0)
        (samples$median - stats::median(samples$median, na.rm = TRUE))/spread else NA_real_
    probes <- data.frame(probe_id = colnames(y), symbol = x$annotation$symbol,
                         describe(2L))
    probes$constant <- apply(y, 2L, function(z) {
        z <- z[!is.na(z)]
        if (length(z) < 2L) NA else min(z) == max(z)
    })
    blocks <- g <- NULL
    if (!is.null(strata) && is.null(group)) stop("Supply group with strata.")
    if (!is.null(group)) {
        g <- inspection_group(x, group)
        b <- if (is.null(strata)) rep("all", nrow(y)) else metadata_value(x, strata)
        if (anyNA(b)) stop("Missing block assignments.")
        counts <- table(factor(b, levels = unique(b)), factor(g, levels = 0:1))
        blocks <- data.frame(block = rownames(counts), controls = counts[, 1],
                             cases = counts[, 2], row.names = NULL)
        blocks$mixed <- blocks$controls > 0 & blocks$cases > 0
    }
    batches <- batch_summary(x, samples$median, g, batch, run_order)
    if (!is.null(run_order)) samples$run_order <- metadata_value(x, run_order)
    if (!is.null(batch)) samples$batch <- qc_labels(x, batch)
    if (!is.null(g)) samples$group <- g
    structure(list(samples = samples, probes = probes, blocks = blocks,
                   batches = batches, replicates = replicate_summary(x, replicates),
                   coverage = panel_coverage(x$annotation$symbol, sets)),
              class = "antibodyome_qc")
}

cohort_reactivity <- function(x, threshold) {
    validate_data(x)
    y <- x$intensities
    if (x$scale != "log") stop("Supply log-scale measurements for reactivity.")
    if (anyNA(y)) stop("Incomplete measurements. Inspect quality_control() first.")
    if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))
        stop("threshold must be a finite number.")
    call_reactivity(y, seq_len(nrow(y)), threshold = threshold)
}

#' Describe the breadth and prevalence of relative reactivity
#'
#' @inheritParams validate_data
#' @param threshold Robust z-score cutoff for [call_reactivity()].
#' @details The reference is the full input cohort. High-prevalence responses
#'   may be masked. Counts refer to probes, including repeated symbols.
#'   The median is on the original input scale before serum centring.
#'   Recompute separately in each cohort. These are descriptive summaries.
#' @return A list with sample and probe tables, reference IDs, threshold and
#'   the number of floored scales. The plot method shows sample breadth
#'   or per-probe prevalence.
#' @examples
#' x <- simulate_antibodyome(effect = 2)
#' d <- describe_repertoire(x)
#' head(d$samples)
#' plot(d, type = "prevalence")
#' @export
describe_repertoire <- function(x, threshold = 3) {
    r <- cohort_reactivity(x, threshold)
    y <- x$intensities
    samples <- data.frame(sample_id = rownames(y), median = apply(y, 1L, stats::median),
                          reactive = rowSums(r$calls), fraction = rowMeans(r$calls))
    probes <- data.frame(probe_id = colnames(y), symbol = x$annotation$symbol,
                         reactive = colSums(r$calls), prevalence = colMeans(r$calls))
    structure(list(samples = samples, probes = probes, threshold = threshold,
                   reference = rownames(y), n_floored = r$n_floored),
              class = "antibodyome_description")
}

#' @export
print.antibodyome_description <- function(x, ...) {
    cat("Relative reactivity in", nrow(x$samples), "sera across", nrow(x$probes),
        "probes (threshold", x$threshold, ")\n")
    cat("Median reactive probes per serum:", stats::median(x$samples$reactive),
        "\nProbes with floored scale:", x$n_floored, "\n")
    invisible(x)
}

#' @export
plot.antibodyome_description <- function(x, type = c("breadth", "prevalence"), ...) {
    type <- match.arg(type)
    if (type == "breadth") {
        z <- x$samples$reactive
        title <- "Reactivity breadth"
        label <- "Reactive probes per serum"
        unit <- "Sera"
    } else {
        z <- x$probes$prevalence
        title <- "Reactivity prevalence"
        label <- "Fraction of reactive sera"
        unit <- "Probes"
    }
    dots <- list(...)
    if (identical(dots$plot, FALSE))
        return(invisible(do.call(graphics::hist, c(list(x = z), dots))))
    args <- list(main = title, xlab = label, ylab = unit, col = "#187B78",
                 border = "white", freq = TRUE)
    args <- utils::modifyList(args, dots)
    invisible(do.call(graphics::hist, c(list(x = z), args)))
}
