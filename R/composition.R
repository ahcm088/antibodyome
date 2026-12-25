#' Describe target sharing and prevalence within one cohort
#'
#' @param x A complete log-scale [antibodyome()] experiment, or a complete
#'   binary matrix of prespecified calls with unique sample and probe IDs.
#' @param group Optional vector of group labels in sample order. In an
#'   experiment a metadata column name is also accepted. Groups may have
#'   unequal sizes. Named vectors are aligned by sample ID.
#' @param unit Count probes or collapse probes to antigen symbols using
#'   any positive call per sample. Symbols require an experiment.
#' @param threshold Robust cutoff for experiments only. Calls use the
#'   entire cohort once, before grouping, as in [describe_repertoire()].
#' @details An observed target has at least one positive sample. Observing
#'   a target in one group alone does not establish biological specificity.
#'   Multiple probes per symbol offer more opportunities for a positive.
#'   Use [repertoire_accumulation()] to compare expected breadth at equal
#'   sample counts. These summaries do not adjust for covariates or test
#'   association. Keep independently processed cohorts separate.
#' @return An antibodyome_composition object. The calls matrix has samples
#'   in rows. counts and prevalence have groups in rows. samples and targets
#'   contain marginal summaries. Each digit of targets$pattern indicates
#'   presence in a group in the displayed row order of summary(). Patterns
#'   include targets never observed. With only one group, only_in, only_here
#'   and shared are unavailable. The reference IDs and cutoff are NULL
#'   for externally supplied calls.
#' @examples
#' x <- simulate_antibodyome()
#' d <- repertoire_composition(x, group = "group")
#' summary(d)
#' head(d$targets)
#' @export
repertoire_composition <- function(x, group = NULL, unit = c("probe", "symbol"),
                                   threshold = 3) {
    unit <- match.arg(unit)
    if (inherits(x, "antibodyome")) {
        calls <- cohort_reactivity(x, threshold)$calls
        reference <- rownames(calls)
        if (is.character(group) && length(group) == 1L)
            group <- metadata_value(x, group)
        symbols <- x$annotation$symbol
    } else {
        if (!missing(threshold)) stop("Do not supply a threshold for binary calls.")
        if (unit != "probe") stop("Symbol aggregation requires an experiment.")
        if (!is.matrix(x) || !(is.numeric(x) || is.logical(x)) ||
            anyNA(x) || !all(x %in% 0:1))
            stop("Supply an experiment or a complete binary matrix.")
        check_ids(rownames(x), "sample_id")
        check_ids(colnames(x), "probe_id")
        calls <- x * 1L
        symbols <- colnames(x)
        threshold <- reference <- NULL
    }
    if (unit == "symbol") {
        calls <- t(rowsum(t(calls), symbols, reorder = FALSE) > 0) * 1L
        multiplicity <- tabulate(match(symbols, colnames(calls)), nbins = ncol(calls))
    } else {
        multiplicity <- rep.int(1L, ncol(calls))
    }
    group <- composition_groups(group, rownames(calls))
    counts <- rowsum(calls, group, reorder = FALSE)
    sizes <- tabulate(match(group, rownames(counts)), nbins = nrow(counts))
    prevalent <- counts > 0
    samples <- data.frame(sample_id = rownames(calls), group = group,
                          breadth = rowSums(calls), row.names = NULL)
    targets <- data.frame(target = colnames(calls), n_probes = multiplicity,
                          positive = colSums(calls), n_groups = colSums(prevalent),
                          pattern = apply(prevalent * 1L, 2, paste0, collapse = ""),
                          row.names = NULL, stringsAsFactors = FALSE)
    targets$only_in <- NA_character_
    single <- targets$n_groups == 1L
    if (nrow(counts) > 1L && any(single))
        targets$only_in[single] <- rownames(counts)[max.col(
            t(prevalent[, single, drop = FALSE]), ties.method = "first")]
    structure(list(calls = calls, samples = samples, targets = targets,
                   counts = counts, prevalence = sweep(counts, 1L, sizes, "/"),
                   sizes = sizes, unit = unit, reference = reference,
                   threshold = threshold), class = "antibodyome_composition")
}

composition_groups <- function(group, ids) {
    if (is.null(group)) return(rep("all", length(ids)))
    if (!is.atomic(group) || !is.null(dim(group)) || length(group) != length(ids) ||
        anyNA(group) || any(!nzchar(trimws(as.character(group)))))
        stop("Supply one nonmissing group per sample.")
    if (!is.null(names(group))) {
        check_ids(names(group), "Named groups")
        if (!setequal(names(group), ids)) stop("Named groups must match the sample IDs.")
        group <- group[ids]
    }
    unname(as.character(group))
}

#' @export
summary.antibodyome_composition <- function(object, ...) {
    present <- object$counts > 0
    n <- rowSums(present)
    exclusive <- rowSums(present[, object$targets$n_groups == 1L, drop = FALSE])
    if (nrow(present) == 1L) exclusive[] <- NA_integer_
    data.frame(group = rownames(present), samples = object$sizes, observed = n,
               only_here = exclusive, shared = n - exclusive,
               mean_breadth = rowSums(object$counts)/object$sizes, row.names = NULL)
}

#' @export
print.antibodyome_composition <- function(x, ...) {
    cat("Repertoire composition by", x$unit, "\n")
    print(summary(x), row.names = FALSE)
    cat("Targets absent in every group:", sum(x$targets$n_groups == 0L), "\n")
    invisible(x)
}

#' Expected target accumulation without replacement
#'
#' @param x Output of [repertoire_composition()].
#' @param common If TRUE stop all curves at the smallest group size.
#' @details For a target observed in f of n samples, the chance of missing it
#'   in a uniformly chosen subset of k samples is choose(n-f,k)/choose(n,k).
#'   The expected count sums inclusion probabilities across targets.
#'   Reference values and calls remain fixed. No extrapolation or interval
#'   for a new population is implied.
#' @return A data frame with group, number of samples and expected targets.
#' @examples
#' d <- repertoire_composition(simulate_antibodyome(), "group")
#' head(repertoire_accumulation(d))
#' @export
repertoire_accumulation <- function(x, common = TRUE) {
    if (!inherits(x, "antibodyome_composition")) stop("Use repertoire_composition().")
    if (!is.logical(common) || length(common) != 1L || is.na(common))
        stop("common must be TRUE or FALSE.")
    do.call(rbind, lapply(seq_along(x$sizes), function(i) {
        n <- x$sizes[i]
        k <- 0:(if (common) min(x$sizes) else n)
        freq <- tabulate(x$counts[i, ], nbins = n)
        expected <- numeric(length(k))
        # Recurrence for the probability of missing all f carriers by draw k.
        for (f in which(freq > 0L)) {
            miss <- cumprod(pmax(0, 1 - f / (n - k[-1L] + 1)))
            expected <- expected + freq[f] * c(0, 1 - miss)
        }
        data.frame(group = rownames(x$counts)[i], samples = k, expected = expected)
    }))
}
