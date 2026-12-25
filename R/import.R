#' Read an intensity table and optional sample and probe tables
#'
#' @param file Delimited text file with sample_id and numeric probe columns.
#' @param metadata,annotation Optional paths to tables keyed by sample_id and
#'   probe_id, respectively. Keys, antigen symbols and codes with leading
#'   zeroes are read as text.
#' @param sep Field separator shared by all files. Defaults to comma.
#' @inheritParams antibodyome
#' @return An [antibodyome()] object. Empty fields and NA denote missing data.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' writeLines(c("sample_id,P1,P2", "001,3,4", "002,5,NA"), f)
#' read_antibodyome(f)
#' unlink(f)
#' @export
read_antibodyome <- function(file, metadata = NULL, annotation = NULL,
                             sep = ",", scale = c("unknown", "log", "linear")) {
    read <- function(path, key, numeric_only = FALSE) {
        if (is.null(path)) return(NULL)
        tab <- utils::read.table(path, sep = sep, header = TRUE, row.names = NULL,
                                 check.names = FALSE, colClasses = "character",
                                 na.strings = c("", "NA"), comment.char = "",
                                 quote = "\"", stringsAsFactors = FALSE)
        if (!key %in% names(tab) || anyDuplicated(names(tab)) ||
            any(!nzchar(trimws(names(tab)))))
            stop("Expected unique columns including ", key, ".")
        for (nm in setdiff(names(tab), key)) {
            if (numeric_only) {
                value <- suppressWarnings(as.numeric(tab[[nm]]))
                if (any(is.na(value) & !is.na(tab[[nm]])))
                    stop("Non-numeric intensity in probe ", nm, ".")
                tab[[nm]] <- value
            } else if (nm != "symbol" && !any(grepl("^0[0-9]", tab[[nm]]))) {
                tab[[nm]] <- utils::type.convert(tab[[nm]], as.is = TRUE,
                                                numerals = "no.loss", tryLogical = FALSE)
            }
        }
        tab
    }
    x <- antibodyome(read(file, "sample_id", TRUE), read(metadata, "sample_id"),
                     read(annotation, "probe_id"), scale = match.arg(scale))
    x$history[[1]]$source <- "delimited files"
    x$history[[1]]$files <- basename(c(file, metadata, annotation))
    x
}

#' Simulate a small demonstration experiment on a log intensity scale
#'
#' @param n Number of sera, at least eight.
#' @param p Number of probes, at least four.
#' @param effect Shift in the first two probes in cases. Zero by default.
#' @param seed Integer seed local to this simulation.
#' @return An [antibodyome()] object with group (0 or 1) and batch columns.
#'   Independent standard normal noise is added to a shared sample effect
#'   (standard deviation 0.4). This example is for software demonstrations.
#' @examples
#' x <- simulate_antibodyome(effect = 2)
#' blocked_test(x, list(panel = c("P1", "P2")), "group", strata = "batch", B = 99)
#' @export
simulate_antibodyome <- function(n = 40L, p = 30L, effect = 0, seed = 1L) {
    whole <- function(v, min) is.numeric(v) && length(v) == 1L && is.finite(v) &&
        v >= min && v <= .Machine$integer.max && v == floor(v)
    if (!whole(n, 8) || !whole(p, 4) || !whole(seed, 0) ||
        !is.numeric(effect) || length(effect) != 1L || !is.finite(effect))
        stop("Invalid n, p, effect or seed.")
    old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
    meta <- data.frame(sample_id = paste0("S", seq_len(n)),
                       group = rep(0:1, length.out = n),
                       batch = rep(c("A", "A", "B", "B"), length.out = n))
    y <- matrix(stats::rnorm(n * p), n, p,
                dimnames = list(meta$sample_id, paste0("P", seq_len(p)))) +
        stats::rnorm(n, sd = 0.4)
    y[, 1:2] <- y[, 1:2] + effect * meta$group
    x <- antibodyome(y, meta, scale = "log")
    x$history[[1]] <- list(action = "simulate", n = n, p = p,
                           effect = effect, seed = seed, rng = RNGkind())
    x
}
