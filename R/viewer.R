# A browser view of the printed array. The division of labour is the point:
# R decides, the page draws. The page never evaluates a threshold and never
# forms a statistic, so no decision it shows can disagree with the package
# that produced it.

#' Open the printed array in a browser
#'
#' @param x An [call_reactivity()] result, or a named list of them computed
#'   on the same experiment with different references. The names become the
#'   reference selector, which is the point of passing more than one.
#' @param layout An [probe_layout()] object placing the probes.
#' @param measured The matrix `x` was computed from.
#' @param groups Optional label per serum, shown beside the serum selector
#'   and used to group it.
#' @param title Heading for the page. Defaults to the dataset dimensions.
#' @param digits Significant digits written for each measurement. The page
#'   reports three decimal places, so the default is already far finer than
#'   anything it shows; raise it to inspect the deposit's own precision, at
#'   a proportional cost in file size.
#' @param dir Directory to write to. Default is a session temporary one.
#' @param browse Open the page. Set `FALSE` to write the files and stop.
#' @return The path to `index.html`, invisibly.
#' @details The page is plain HTML, CSS and JavaScript with the data written
#'   beside it. It opens from the filesystem, needs no server and no network,
#'   and **nothing is uploaded**, which is the only arrangement fit for sera
#'   from identifiable people.
#'
#'   What travels to the page is the measurement matrix, the reference and
#'   spread of each probe, the level removed from each serum, and the calls.
#'   The page rescales for colour and for the numbers it reports under the
#'   cursor, using the reference R estimated; it does not re-estimate one,
#'   and **the calls are read, never recomputed**. A threshold comparison is
#'   where a last-bit difference between two implementations turns into a
#'   different answer, so that comparison is made once, in R.
#'
#'   Values are written to `digits` significant figures, so the page's own
#'   arithmetic inherits that rounding: with the default, a rescaled value
#'   carries about six good digits. That is invisible at the three decimals
#'   it prints, and it is a further reason the page is not allowed to decide
#'   anything. A rounding of this size changes a threshold comparison, which
#'   is why the comparison is not made here.
#'
#'   The data file is plain text and holds one number per probe per serum,
#'   about 11 bytes each at the default, plus 2 bytes per measurement for
#'   every reference's calls. Measured: a 102 by 7469 array with two
#'   references writes 13 MB, which a browser parses in a moment from disk
#'   but is worth trimming before putting on the web. Pass fewer sera, or
#'   lower `digits`, if that matters.
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(20 * 64), 20, 64,
#'             dimnames = list(paste0("s", 1:20), paste0("ag", 1:64)))
#' Y[1:10, 1:4] <- Y[1:10, 1:4] + 6
#' r <- call_reactivity(Y, controls = 11:20)
#' l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
#' p <- view_plate(r, l, Y, groups = rep(c("case", "control"), each = 10),
#'                 dir = tempfile(), browse = FALSE)
#' basename(list.files(dirname(p)))
#'
#' @seealso [plate_view()] for the same stages as a figure.
#' @export
view_plate <- function(x, layout, measured, groups = NULL, title = NULL,
                       digits = 7, dir = NULL, browse = interactive()) {
    if (!is.numeric(digits) || length(digits) != 1L || is.na(digits) ||
        digits < 3 || digits > 17)
        stop("`digits` must be a single number between 3 and 17.")
    refs <- if (inherits(x, "antibodyome_reactivity")) list(x) else x
    if (!is.list(refs) || !length(refs) ||
        !all(vapply(refs, inherits, logical(1), "antibodyome_reactivity")))
        stop("`x` must be a call_reactivity() result or a list of them.")
    if (is.null(names(refs)))
        names(refs) <- if (length(refs) == 1L) "reference" else
            sprintf("reference %d", seq_along(refs))
    if (anyDuplicated(names(refs)) || any(!nzchar(names(refs))))
        stop("the references need distinct, nonempty names.")
    if (!inherits(layout, "antibodyome_layout"))
        stop("`layout` must be a probe_layout() object.")
    measured <- as.matrix(measured)
    for (r in refs)
        if (!identical(dim(measured), dim(r$z)) ||
            !identical(dimnames(measured), dimnames(r$z)))
            stop("every reference must come from the matrix given as ",
                 "`measured`, with the same names.")
    if (!is.null(groups) && length(groups) != nrow(measured))
        stop("`groups` needs one label per serum.")

    # Only the placed probes travel, in the layout's own order, so the page
    # indexes the grid and the data with one number.
    j <- match(layout$probes, colnames(measured))
    if (anyNA(j))
        stop("the layout places probes the experiment does not have: ",
             paste(sQuote(utils::head(layout$probes[is.na(j)], 3)),
                   collapse = ", "), ".")

    if (is.null(dir)) dir <- tempfile("antibodyome-plate")
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    src <- system.file("viewer", package = "antibodyome")
    if (!nzchar(src)) stop("the viewer files are missing from the package.")
    file.copy(list.files(src, full.names = TRUE), dir, overwrite = TRUE)

    writeLines(c("// Written by antibodyome::view_plate(). Data, not code.",
                 paste0("window.PLATE = ",
                        plate_payload(refs, layout, measured, j, groups,
                                      title, digits),
                        ";")),
               file.path(dir, "plate-data.js"))
    index <- file.path(dir, "index.html")
    if (isTRUE(browse)) utils::browseURL(index)
    invisible(index)
}

plate_payload <- function(refs, layout, measured, j, groups, title, digits) {
    old <- json_digits(digits)
    on.exit(json_digits(old), add = TRUE)
    if (is.null(title))
        title <- sprintf("%d sera x %d probes", nrow(measured), length(j))
    arr <- function(x) I(json_array(x))
    one <- function(nm) {
        r <- refs[[nm]]
        json_object(
            name = nm, threshold = r$threshold,
            n_controls = r$n_controls, centred = r$centered,
            controls = arr(unname(which(r$is_control))),
            location = arr(unname(r$location[j])),
            scale = arr(unname(r$scale[j])),
            floored = arr(unname(r$floored[j])),
            shift = arr(unname(r$shift)),
            # Read, never recomputed: the one comparison that decides.
            calls = arr(as.integer(t(r$calls[, j, drop = FALSE]))))
    }
    json_object(
        title = title,
        package = as.character(utils::packageVersion("antibodyome")),
        probes = arr(layout$probes), sera = arr(rownames(measured)),
        groups = if (is.null(groups)) NULL else arr(as.character(groups)),
        layout = I(json_object(
            x = arr(layout$grid$x), y = arr(layout$grid$y),
            width = layout$grid$width, height = layout$grid$height,
            block_width = layout$grid$block_width,
            block_height = layout$grid$block_height,
            block = arr(layout$block), row = arr(layout$row),
            column = arr(layout$column),
            gap = layout$gap, replicate = layout$replicate,
            n_blocks = layout$n_blocks, across = layout$arrangement[1],
            down = layout$arrangement[2], measured = layout$measured,
            source = if (is.na(layout$source)) NULL else layout$source)),
        measured = arr(as.numeric(t(measured[, j, drop = FALSE]))),
        references = I(json_array(lapply(names(refs), one))))
}

## ---- a small emitter, so the package takes no JSON dependency -------------

json_string <- function(s) {
    s <- gsub("\\", "\\\\", as.character(s), fixed = TRUE)
    s <- gsub("\"", "\\\"", s, fixed = TRUE)
    s <- gsub("\n", "\\n", s, fixed = TRUE)
    s <- gsub("\r", "\\r", s, fixed = TRUE)
    s <- gsub("\t", "\\t", s, fixed = TRUE)
    # Lone separators and controls are legal in JSON strings only escaped.
    s <- gsub("[\x01-\x08\x0b\x0c\x0e-\x1f]", "", s, useBytes = TRUE)
    paste0("\"", s, "\"")
}

# Display precision, set once per payload rather than threaded through
# every emitter. The page never decides on these numbers, so rounding them
# costs nothing a reader can see.
json_env <- new.env(parent = emptyenv())
json_env$digits <- 7L

json_digits <- function(d) {
    old <- json_env$digits
    if (!missing(d)) json_env$digits <- as.integer(d)
    invisible(old)
}

json_number <- function(x) {
    out <- format(x, digits = json_env$digits, trim = TRUE, justify = "none")
    out[!is.finite(x)] <- "null"
    out
}

json_scalars <- function(x) {
    if (is.logical(x)) ifelse(is.na(x), "null", ifelse(x, "true", "false"))
    else if (is.numeric(x)) json_number(x)
    else json_string(x)
}

# Length is not a type. A vector of one probe is still a list of probes, so
# the caller says which fields are arrays rather than letting the data decide.
json_array <- function(x) {
    # paste0() recycles a zero-length argument to "", which would emit a
    # one-element array holding an empty string instead of an empty one.
    if (!length(x)) return("[]")
    if (is.list(x))
        return(paste0("[", paste(vapply(x, identity, character(1)),
                                 collapse = ","), "]"))
    paste0("[", paste(json_scalars(x), collapse = ","), "]")
}

json_value <- function(x) {
    if (is.null(x)) return("null")
    if (inherits(x, "AsIs")) return(paste(as.character(x), collapse = ""))
    if (is.list(x)) return(json_array(x))
    if (length(x) != 1L)
        stop("json_object() takes scalars; wrap a vector in json_array().")
    json_scalars(x)
}

json_object <- function(...) {
    f <- list(...)
    f <- f[!vapply(f, is.null, logical(1))]
    paste0("{", paste(sprintf("%s:%s", json_string(names(f)),
                              vapply(f, json_value, character(1))),
                      collapse = ","), "}")
}
