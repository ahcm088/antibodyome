#' Assemble an autoantibody array experiment
#'
#' @param data Numeric matrix (samples by probes) with unique row and column
#'   names, a numeric data frame with row names or a sample_id column, or
#'   a SummarizedExperiment (probes by samples, transposed on import).
#' @param metadata,annotation Data frames keyed by sample_id and probe_id,
#'   respectively, or by explicit row names. Order is immaterial. The optional
#'   symbol column maps probes to antigens. Multiple probes may share a symbol.
#'   By default the probe IDs serve as symbols.
#' @param scale Measurement scale. Values are stored unchanged.
#' @param assay Assay name or number. Required for multiple assays.
#' @details Missing measurements are allowed for inspection. Supply complete
#'   measurements for [blocked_test()]. Importing a SummarizedExperiment
#'   materializes one dense assay and uses its colData and rowData.
#' @return An antibodyome object containing intensities, metadata, annotation,
#'   scale and history. Use subset(x, samples = ..., probes = ...) with IDs
#'   or logical masks. Matrix dimensions are retained.
#' @examples
#' x <- simulate_antibodyome()
#' summary(x)
#' subset(x, samples = x$metadata$group == 0)
#' @export
antibodyome <- function(data, metadata = NULL, annotation = NULL,
                        scale = c("unknown", "log", "linear"), assay = NULL) {
    scale <- match.arg(scale)
    source <- "matrix"
    if (inherits(data, "SummarizedExperiment")) {
        if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
            stop("Install SummarizedExperiment to import this object.")
        if (!is.null(metadata) || !is.null(annotation))
            stop("Use the colData and rowData of the SummarizedExperiment.")
        if (is.null(assay)) {
            if (length(SummarizedExperiment::assays(data)) != 1L)
                stop("Choose one assay by name or number.")
            assay <- 1L
        }
        if (length(assay) != 1L || is.na(assay) ||
            !(is.character(assay) || (is.numeric(assay) && is.finite(assay) &&
              assay >= 1 && assay == floor(assay))))
            stop("Choose one assay by name or number.")
        source <- paste("SummarizedExperiment assay", assay)
        metadata <- as.data.frame(SummarizedExperiment::colData(data))
        annotation <- as.data.frame(SummarizedExperiment::rowData(data))
        data <- t(as.matrix(SummarizedExperiment::assay(data, assay)))
        for (key in c("sample_id", "probe_id")) {
            tab <- if (key == "sample_id") metadata else annotation
            ids <- if (key == "sample_id") rownames(data) else colnames(data)
            if (key %in% names(tab) && !identical(as.character(tab[[key]]), ids))
                stop(key, " conflicts with the assay names.")
        }
    } else if (!is.null(assay)) {
        stop("assay requires a SummarizedExperiment.")
    }
    if (is.data.frame(data)) {
        if (anyDuplicated(names(data))) stop("Duplicated data column names.")
        ids <- table_ids(data, "sample_id")
        data[["sample_id"]] <- NULL
        data <- as.matrix(data)
        rownames(data) <- ids
        source <- "data frame"
    }
    check_intensities(data)
    metadata <- align_table(metadata, "sample_id", rownames(data))
    annotation <- align_table(annotation, "probe_id", colnames(data))
    if (!"symbol" %in% names(annotation)) annotation$symbol <- annotation$probe_id
    annotation$symbol <- as.character(annotation$symbol)
    x <- structure(list(intensities = data, metadata = metadata,
                        annotation = annotation, scale = scale,
                        history = list(list(action = "import", source = source,
                                            scale = scale, dimensions = dim(data)))),
                   class = "antibodyome")
    validate_data(x)
    x
}

check_ids <- function(ids, key) {
    if (!is.character(ids) || !length(ids) || anyNA(ids) ||
        any(!nzchar(trimws(ids))) || anyDuplicated(ids))
        stop(key, " requires unique, nonempty identifiers.")
    ids
}

check_intensities <- function(x) {
    if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x))
        stop("Supply a nonempty numeric matrix of intensities.")
    if (any(is.infinite(x)) || any(is.nan(x)))
        stop("Use NA for missing values. Infinite values and NaN are invalid.")
    check_ids(rownames(x), "sample_id")
    check_ids(colnames(x), "probe_id")
}

table_ids <- function(tab, key) {
    if (key %in% names(tab)) {
        ids <- tab[[key]]
        if (!is.atomic(ids) || !is.null(dim(ids))) stop("Invalid ", key, ".")
        ids <- as.character(ids)
    } else {
        if (.row_names_info(tab, 1L) <= 0L)
            stop("Supply ", key, " or explicit row names.")
        ids <- rownames(tab)
    }
    check_ids(ids, key)
}

align_table <- function(tab, key, ids) {
    if (is.null(tab)) tab <- data.frame(row.names = ids)
    if (!is.data.frame(tab) || anyDuplicated(names(tab)))
        stop("Expected a data frame with unique columns for ", key, ".")
    keys <- table_ids(tab, key)
    if (!setequal(keys, ids)) stop(key, " must match the matrix IDs exactly.")
    tab[[key]] <- keys
    tab <- tab[match(ids, keys), , drop = FALSE]
    rownames(tab) <- ids
    tab[c(key, setdiff(names(tab), key))]
}

#' Validate experiment identifiers, alignment and measurements
#'
#' @details
#' Every function that reads intensities calls this first, so an object that
#' passes here can be analysed without further checking. It is exported so a
#' pipeline can assert the contract after building an object by hand, rather
#' than discovering a misalignment inside a permutation loop.
#'
#' @param x An [antibodyome()] object.
#' @return Invisibly TRUE on success. Invalid objects raise an error.
#' @examples
#' x <- simulate_antibodyome(n = 12, p = 8, seed = 1)
#' # TRUE is returned invisibly; the function is called for the error it raises
#' isTRUE(validate_data(x))
#'
#' # the contract is about alignment, not only about types
#' broken <- x
#' rownames(broken$intensities) <- rev(rownames(broken$intensities))
#' try(validate_data(broken))
#'
#' @seealso [antibodyome()] for the object this validates.
#' @export
validate_data <- function(x) {
    if (!inherits(x, "antibodyome")) stop("Expected an antibodyome experiment.")
    check_intensities(x$intensities)
    if (!is.null(x$original)) {
        original <- x$original$intensities
        check_intensities(original)
        if (!identical(dimnames(original), dimnames(x$intensities)))
            stop("Original measurements are not aligned with the matrix.")
    }
    for (key in c("sample_id", "probe_id")) {
        tab <- if (key == "sample_id") x$metadata else x$annotation
        ids <- if (key == "sample_id") rownames(x$intensities) else colnames(x$intensities)
        if (!is.data.frame(tab) || anyDuplicated(names(tab)) ||
            !identical(tab[[key]], ids) || !identical(rownames(tab), ids))
            stop(key, " is not aligned with the matrix.")
    }
    s <- x$annotation[["symbol"]]
    if (!is.character(s) || !is.null(dim(s)) || length(s) != ncol(x$intensities) ||
        anyNA(s) || any(!nzchar(trimws(s))))
        stop("Supply nonempty symbol values for all probes.")
    if (length(x$scale) != 1L || !x$scale %in% c("unknown", "log", "linear"))
        stop("Invalid scale.")
    invisible(TRUE)
}

#' Add or update probe annotations by ID
#'
#' @details
#' The annotation is matched by probe id, not by position, so the incoming
#' rows may be in any order. Columns already present are overwritten and the
#' rest are kept, which is how a panel column is added to an object that
#' already carries antigen symbols.
#'
#' Updating `symbol` changes which probes a prespecified antigen set matches,
#' because sets are resolved against symbols and several probes may share one.
#'
#' @inheritParams validate_data
#' @param annotation A data frame covering every probe, keyed by probe_id
#'   or explicit row names. Supply a symbol column to update antigen names.
#' @return A new experiment retaining other annotation columns.
#' @examples
#' x <- simulate_antibodyome(n = 12, p = 6, seed = 1)
#' head(x$annotation, 3)
#'
#' # two probes per antigen, supplied out of order to show matching is by id
#' extra <- data.frame(probe_id = rev(colnames(x$intensities)),
#'                     symbol = rev(rep(c("RO60", "LA", "SM"), each = 2)),
#'                     panel = rev(rep(c("nuclear", "nuclear", "spliceosome"),
#'                                     each = 2)))
#' y <- annotate_antigens(x, extra)
#' y$annotation
#'
#' # a set of three antigens now covers six probes
#' table(y$annotation$symbol)
#'
#' @seealso [antibodyome()], [validate_data()].
#' @export
annotate_antigens <- function(x, annotation) {
    validate_data(x)
    tab <- align_table(annotation, "probe_id", colnames(x$intensities))
    if ("symbol" %in% names(tab)) tab$symbol <- as.character(tab$symbol)
    x$annotation[names(tab)] <- tab
    x$history <- c(x$history, list(list(action = "annotate", columns = names(tab))))
    validate_data(x)
    x
}

select_ids <- function(index, ids) {
    if (is.null(index)) return(ids)
    if (is.logical(index) && length(index) == length(ids) && !anyNA(index))
        index <- ids[index]
    check_ids(index, "Selection")
    if (!all(index %in% ids)) stop("Unknown ID in selection.")
    index
}

#' @export
subset.antibodyome <- function(x, subset, ..., samples = NULL, probes = NULL) {
    if (!missing(subset) || ...length()) stop("Use named samples or probes.")
    validate_data(x)
    i <- select_ids(samples, rownames(x$intensities))
    j <- select_ids(probes, colnames(x$intensities))
    x$intensities <- x$intensities[i, j, drop = FALSE]
    if (!is.null(x$original))
        x$original$intensities <- x$original$intensities[i, j, drop = FALSE]
    x$metadata <- x$metadata[i, , drop = FALSE]
    x$annotation <- x$annotation[j, , drop = FALSE]
    x$history <- c(x$history, list(list(action = "subset", samples = i, probes = j)))
    validate_data(x)
    x
}

#' @export
summary.antibodyome <- function(object, ...) {
    validate_data(object)
    y <- object$intensities
    data.frame(samples = nrow(y), probes = ncol(y),
               antigens = length(unique(object$annotation$symbol)),
               missing = sum(is.na(y)), scale = object$scale)
}

#' @export
print.antibodyome <- function(x, ...) {
    cat("Autoantibody array\n")
    print(summary(x), row.names = FALSE)
    invisible(x)
}
