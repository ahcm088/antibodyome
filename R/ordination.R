#' Pairwise repertoire dissimilarities
#'
#' @param x Output of [repertoire_composition()].
#' @param method Binary Jaccard or Sorensen dissimilarity.
#' @details For a pair with a shared positives and b and c positives unique
#'   to one sample, the distances are (b+c)/(a+b+c) and (b+c)/(2a+b+c).
#'   Joint absences make no contribution. A pair of empty repertoires has
#'   undefined dissimilarity (NA). An empty and a nonempty sample have
#'   distance one. The diagonal follows the zero convention of dist.
#' @return A dist object labelled by sample IDs. Memory use is quadratic
#'   in the number of samples.
#' @examples
#' x <- simulate_antibodyome(n = 8)
#' repertoire_distance(repertoire_composition(x, threshold = 1))
#' @export
repertoire_distance <- function(x, method = c("jaccard", "sorensen")) {
    if (!inherits(x, "antibodyome_composition")) stop("Use repertoire_composition().")
    method <- match.arg(method)
    shared <- tcrossprod(x$calls)
    total <- outer(diag(shared), diag(shared), "+")
    den <- if (method == "jaccard") total - shared else total
    den[den == 0] <- NA_real_
    d <- stats::as.dist((total - 2 * shared) / den)
    attr(d, "method") <- method
    d
}

#' Explore log intensities by PCA or binary calls by principal coordinates
#'
#' @param x A log-scale [antibodyome()] experiment for centred, unscaled PCA,
#'   or a [repertoire_composition()] result for principal coordinates (PCoA).
#' @param group Optional group for colouring PCA, as in [repertoire_composition()].
#'   PCoA retains the grouping of x. Groups never enter the decomposition.
#' @inheritParams repertoire_distance
#' @details PCoA uses double centring of squared dissimilarities without
#'   a Euclidean correction. Eigenvalues can be negative. The plotted
#'   fractions use only positive eigenvalues. Inspect negative_fraction,
#'   the absolute negative mass divided by the total absolute eigenvalue mass.
#'   Empty pairs and constant inputs require review. No sera are removed.
#' @return A list with sample coordinates (up to two positive axes), spectrum,
#'   axis fractions, negative_fraction, method and distance. PCA also returns
#'   probe loadings. Use plot() for a two-axis view with ggplot2.
#' @examples
#' x <- simulate_antibodyome()
#' fit <- repertoire_ordination(x, group = "group")
#' head(fit$coordinates)
#' @export
repertoire_ordination <- function(x, group = NULL, method = c("jaccard", "sorensen")) {
    if (inherits(x, "antibodyome")) {
        validate_data(x)
        if (!missing(method)) stop("A distance method is only used for composition.")
        y <- x$intensities
        if (x$scale != "log" || anyNA(y))
            stop("PCA requires complete log-scale measurements.")
        if (nrow(y) < 2L) stop("At least two samples are needed.")
        if (is.character(group) && length(group) == 1L) group <- metadata_value(x, group)
        group <- composition_groups(group, rownames(y))
        fit <- stats::prcomp(y, center = TRUE, scale. = FALSE, rank. = 2L)
        values <- fit$sdev^2
        scores <- fit$x
        loadings <- fit$rotation
        distance <- NULL
        label <- "PCA"
    } else if (inherits(x, "antibodyome_composition")) {
        if (!is.null(group)) stop("Define group in repertoire_composition().")
        if (nrow(x$calls) < 2L) stop("At least two samples are needed.")
        group <- x$samples$group
        distance <- match.arg(method)
        squared <- as.matrix(repertoire_distance(x, distance))^2
        if (anyNA(squared))
            stop("Undefined distances between empty repertoires. Review sample breadth.")
        centered <- sweep(squared, 1L, rowMeans(squared), "-")
        gram <- -0.5 * sweep(centered, 2L, colMeans(centered), "-")
        fit <- eigen(gram, symmetric = TRUE)
        values <- fit$values
        axes <- seq_len(min(2L, length(values)))
        scores <- sweep(fit$vectors[, axes, drop = FALSE], 2L,
                        sqrt(pmax(0, values[axes])), "*")
        rownames(scores) <- rownames(x$calls)
        loadings <- NULL
        label <- "PCoA"
    } else stop("Use antibodyome() or repertoire_composition().")
    tol <- max(abs(values)) * length(values) * .Machine$double.eps
    values[abs(values) <= tol] <- 0
    n <- sum(values > 0)
    if (!n) stop("No positive axes. The samples are indistinguishable.")
    axes <- seq_len(min(2L, n))
    scores <- scores[, axes, drop = FALSE]
    colnames(scores) <- paste0("axis", axes)
    if (!is.null(loadings)) loadings <- loadings[, axes, drop = FALSE]
    structure(list(method = label, distance = distance, eigenvalues = values,
                   fraction = values[axes] / sum(values[values > 0]),
                   negative_fraction = sum(abs(values[values < 0])) / sum(abs(values)),
                   coordinates = data.frame(sample_id = rownames(scores),
                                            group = group, scores, row.names = NULL),
                   loadings = loadings),
              class = "antibodyome_ordination")
}
