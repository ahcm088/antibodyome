#' Summarize within-group and between-group dissimilarity
#'
#' @inheritParams repertoire_distance
#' @return One row per unordered group pair, including within-group pairs.
#'   Counts include all distinct serum pairs, the number with finite
#'   distance, and the number undefined. Means and medians are computed
#'   over defined pairs only. No standard errors or tests are supplied
#'   because pairs sharing a serum are dependent.
#' @examples
#' x <- simulate_antibodyome()
#' repertoire_heterogeneity(repertoire_composition(x, "group"))
#' @export
repertoire_heterogeneity <- function(x, method = c("jaccard", "sorensen")) {
    method <- match.arg(method)
    d <- as.matrix(repertoire_distance(x, method))
    groups <- rownames(x$counts)
    indices <- lapply(groups, function(g) which(x$samples$group == g))
    ij <- which(upper.tri(matrix(FALSE, length(groups), length(groups)), diag = TRUE),
                arr.ind = TRUE)
    do.call(rbind, lapply(seq_len(nrow(ij)), function(k) {
        i <- ij[k, 1L]
        j <- ij[k, 2L]
        block <- d[indices[[i]], indices[[j]], drop = FALSE]
        values <- if (i == j) block[lower.tri(block)] else as.vector(block)
        valid <- values[is.finite(values)]
        data.frame(first = groups[i], second = groups[j], method = method,
                   pairs = length(values), defined = length(valid),
                   undefined = length(values) - length(valid),
                   mean = if (length(valid)) mean(valid) else NA_real_,
                   median = if (length(valid)) stats::median(valid) else NA_real_)
    }))
}
