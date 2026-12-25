#' Describe how nonnegative signal is distributed across probes
#'
#' @inheritParams validate_data
#' @param missing Reject incomplete measurements ("error") or explicitly
#'   summarize only observed probes in each sample ("observed").
#' @details Use linear nonnegative weights with a justified zero. Each probe
#'   counts separately, including repeated symbols. Positive signal is not a
#'   reactivity call. Background signal and differential coverage can change
#'   the measures. For binary weights the three Hill numbers coincide whenever
#'   there is a positive weight. No pseudocount or back-transformation is used.
#' @return One row per sample. coverage is the measured fraction of the panel.
#'   hill0 counts positive weights. For relative weights p, shannon is
#'   -sum(p log p), hill1 its exponential, simpson the concentration sum(p^2)
#'   and hill2 its reciprocal. gini includes measured zeroes and uses the
#'   uncorrected convention (maximum 1 - 1/n for n observed probes).
#'   With zero total weight only the counts and coverage are defined.
#'   With no measurements even hill0 is unavailable.
#' @examples
#' y <- rbind(a = c(1, 1, 1), b = c(0, 0, 3))
#' colnames(y) <- c("P1", "P2", "P3")
#' repertoire_diversity(antibodyome(y, scale = "linear"))
#' @export
repertoire_diversity <- function(x, missing = c("error", "observed")) {
    validate_data(x)
    missing <- match.arg(missing)
    y <- x$intensities
    if (x$scale != "linear" || any(y < 0, na.rm = TRUE))
        stop("Diversity requires nonnegative linear weights.")
    if (missing == "error" && anyNA(y))
        stop("Incomplete measurements. Review coverage before using observed probes.")
    metrics <- function(z) {
        z <- z[!is.na(z)]
        n <- length(z)
        k <- sum(z > 0)
        out <- c(observed = n, coverage = n/ncol(y), hill0 = if (n) k else NA_real_,
                 shannon = NA_real_, hill1 = NA_real_, simpson = NA_real_,
                 hill2 = NA_real_, gini = NA_real_)
        if (!k) return(out)
        z <- sort.int(z / max(z))
        p <- z / sum(z)
        positive <- p[p > 0]
        entropy <- -sum(positive * log(positive))
        concentration <- sum(p^2)
        gini <- sum((2 * seq_along(p) - n - 1) * p)/n
        out[4:8] <- c(entropy, exp(entropy), concentration, 1/concentration, gini)
        out
    }
    data.frame(sample_id = rownames(y), t(apply(y, 1, metrics)), row.names = NULL)
}
