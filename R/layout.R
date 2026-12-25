# Physical geometry of a printed array. Everything that draws a slide reads
# this layer, so the distinction between measured coordinates and an
# illustrative arrangement is made once, here, and travels with the object.

#' Describe where each probe sits on the printed array
#'
#' @param probes Unique probe identifiers, in any order. They are matched by
#'   name when a layout is applied to a matrix, so they must be the column
#'   names of the experiment.
#' @param block,row,column Integer position of each probe, one entry per
#'   probe, or a single value shared by all of them. `block` indexes the
#'   subarray; `row` and `column` index the spot within it. Origins are
#'   arbitrary and are normalised on construction.
#' @param replicate Spots printed per probe, adjacent along the row. Protein
#'   arrays commonly print in duplicate and deposit one value per probe, in
#'   which case the replicates carry the same value and the drawing shows the
#'   printed pair rather than a single spot. See the note in [plate_view()].
#' @param arrangement Blocks across and down the slide, as `c(across, down)`.
#'   Platform files rarely record it. Left `NULL`, [infer_arrangement()]
#'   chooses the tiling whose outline is closest to `aspect`.
#' @param aspect Target ratio of slide height to width, used only when
#'   `arrangement` is inferred. The default suits a 1 x 3 inch microscope
#'   slide.
#' @param gap Blank spots left between neighbouring blocks when drawing.
#' @param measured Whether the coordinates come from a platform description.
#'   `FALSE` marks an illustrative arrangement, and every figure drawn from
#'   such a layout carries that mark; see [synthetic_layout()].
#' @param source Free text recording where the coordinates came from. It is
#'   printed with the object and written into figures.
#' @return An `antibodyome_layout` object.
#' @details The object stores the drawing grid alongside the raw coordinates,
#'   so a figure and an exported view place a probe identically.
#'
#'   A layout asserts geometry, not provenance. Nothing here checks that the
#'   coordinates belong to the experiment they are applied to: that is what
#'   `measured` and `source` are for, and why [layout_from_gpl()] reports the
#'   column it matched on and the fraction it matched.
#' @examples
#' l <- probe_layout(c("p1", "p2", "p3", "p4"), block = c(1, 1, 2, 2),
#'                   row = c(1, 2, 1, 2), column = c(1, 1, 1, 1))
#' l
#'
#' @seealso [layout_from_gpl()] to read coordinates from a platform file,
#'   [synthetic_layout()] when none exist, and [plate_view()] to draw one.
#' @export
probe_layout <- function(probes, block, row, column, replicate = 1L,
                         arrangement = NULL, aspect = 3, gap = 2L,
                         measured = TRUE, source = NULL) {
    probes <- check_ids(probes, "probes")
    n <- length(probes)
    pos <- lapply(list(block = block, row = row, column = column), function(v) {
        # A single value stands for the whole array, which is how a
        # one-block layout is written. Nothing else is recycled: a length
        # that neither matches nor is one is a mistake, not a shorthand.
        if (is.numeric(v) && length(v) == 1L) v <- rep(v, n)
        if (!is.numeric(v) || length(v) != n || anyNA(v) || any(v != floor(v)))
            stop("block, row and column must be whole numbers, one per probe ",
                 "or one for all of them.")
        as.integer(v)
    })
    if (!is.numeric(replicate) || length(replicate) != 1L || is.na(replicate) ||
        replicate < 1 || replicate != floor(replicate))
        stop("`replicate` must be a single positive whole number.")
    if (!is.numeric(gap) || length(gap) != 1L || is.na(gap) || gap < 0)
        stop("`gap` must be a single nonnegative number.")
    replicate <- as.integer(replicate)
    gap <- as.integer(gap)

    block <- pos$block - min(pos$block) + 1L
    row <- pos$row - min(pos$row) + 1L
    column <- pos$column - min(pos$column) + 1L
    nb <- max(block)
    bw <- max(column) + replicate - 1L
    bh <- max(row)
    if (is.null(arrangement)) arrangement <- infer_arrangement(nb, bw, bh, aspect, gap)
    if (!is.numeric(arrangement) || length(arrangement) != 2L ||
        anyNA(arrangement) || any(arrangement < 1) ||
        prod(arrangement) < nb)
        stop("`arrangement` must be two positive numbers whose product is at ",
             "least the number of blocks (", nb, ").")
    arrangement <- as.integer(arrangement)

    bx <- (block - 1L) %% arrangement[1]
    by <- (block - 1L) %/% arrangement[1]
    grid <- list(x = bx * (bw + gap) + column,
                 y = by * (bh + gap) + row,
                 width = arrangement[1] * (bw + gap) - gap,
                 height = arrangement[2] * (bh + gap) - gap,
                 block_width = bw, block_height = bh)

    structure(list(probes = probes, block = block, row = row, column = column,
                   replicate = replicate, arrangement = arrangement, gap = gap,
                   n_blocks = nb, grid = grid, measured = isTRUE(measured),
                   source = if (is.null(source)) NA_character_ else
                       as.character(source)[1]),
              class = "antibodyome_layout")
}

#' Choose how blocks tile the slide
#'
#' @param n_blocks Number of blocks to place.
#' @inheritParams probe_layout
#' @param block_width,block_height Spots across and down one block.
#' @return `c(across, down)`, the tiling whose outline is closest to `aspect`.
#' @details Platform files number the blocks but seldom say how they sit on
#'   the glass. Among the factorisations of `n_blocks`, this returns the one
#'   whose drawn outline best matches the slide, which for a standard slide
#'   usually recovers the real tiling. It is a guess from shape, so a layout
#'   built this way should be checked against the array's own documentation
#'   before a figure is published.
#' @examples
#' infer_arrangement(48, block_width = 22, block_height = 20)
#' @export
infer_arrangement <- function(n_blocks, block_width, block_height, aspect = 3,
                              gap = 2L) {
    if (!is.numeric(n_blocks) || length(n_blocks) != 1L || n_blocks < 1)
        stop("`n_blocks` must be a single positive number.")
    n_blocks <- as.integer(n_blocks)
    across <- seq_len(n_blocks)
    across <- across[n_blocks %% across == 0L]
    down <- n_blocks %/% across
    w <- across * (block_width + gap) - gap
    h <- down * (block_height + gap) - gap
    best <- which.min(abs(log(h / w) - log(aspect)))
    c(across = across[best], down = down[best])
}

#' Read spot coordinates from a GEO platform description
#'
#' @param file Path to a platform SOFT file, as deposited at GEO. The table
#'   must carry `Block`, `Row` and `Column`.
#' @param probes Probe identifiers to place. Normally `colnames()` of the
#'   experiment. Every candidate identifier column of the table is tried and
#'   the one matching the most probes is used. Platforms are keyed by
#'   accession while experiments are often keyed by symbol: pass a **named**
#'   vector, names being the identifiers to carry into the layout and values
#'   the ones to look up in the table, and the returned layout speaks the
#'   experiment's own names.
#' @param on Name of the table column to match `probes` against. Left `NULL`,
#'   it is chosen by match count and reported.
#' @param min_matched Smallest acceptable fraction of `probes` placed. Below
#'   it the call fails rather than returning a layout that silently drops
#'   most of the array.
#' @inheritParams probe_layout
#' @return An `antibodyome_layout` with `measured = TRUE`, carrying the file,
#'   the matched column and the matched fraction in `source`.
#' @details Probes the table does not place are dropped, and the number
#'   dropped is reported by the print method. Platforms that print in
#'   duplicate often list only one spot of each pair, which shows up as
#'   columns of a single parity; pass `replicate = 2` to draw the pair.
#' @examples
#' # Platform files are large and are not shipped with the package.
#' \dontrun{
#' layout_from_gpl("GPL27459_soft", probes = colnames(Y), replicate = 2)
#'
#' # The experiment is keyed by symbol and the platform by accession.
#' layout_from_gpl("GPL27459_soft", replicate = 2,
#'                 probes = setNames(features$accession, features$symbol))
#' }
#' @seealso [probe_layout()] for the object this returns.
#' @export
layout_from_gpl <- function(file, probes, on = NULL, replicate = 1L,
                            arrangement = NULL, aspect = 3, gap = 2L,
                            min_matched = 0.5) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file))
        stop("`file` must be the path to one existing platform file.")
    # Names, when given, are what the layout will be keyed by; the values are
    # only the lookup into the platform's own vocabulary.
    label <- if (is.null(names(probes))) probes else names(probes)
    label <- check_ids(label, "probes")
    probes <- as.character(probes)
    tab <- read_platform_table(file)
    need <- c("Block", "Row", "Column")
    miss <- setdiff(need, names(tab))
    if (length(miss))
        stop("the platform table has no ", paste(miss, collapse = ", "),
             " column, so it does not record spot positions.")

    keys <- setdiff(names(tab), need)
    if (!is.null(on)) {
        if (!is.character(on) || length(on) != 1L || !on %in% names(tab))
            stop("`on` must name one column of the platform table.")
        keys <- on
    }
    hits <- vapply(keys, function(k) sum(probes %in% tab[[k]]), integer(1))
    if (!length(hits) || max(hits) == 0L)
        stop("no column of the platform table matches any probe.")
    key <- keys[which.max(hits)]
    rate <- max(hits) / length(probes)
    if (rate < min_matched)
        stop(sprintf("only %.1f%% of probes were placed, matching on %s. ",
                     100 * rate, key),
             "Pass `on` to choose another column, or lower `min_matched` if ",
             "a partial array is intended.")

    idx <- match(probes, tab[[key]])
    keep <- !is.na(idx)
    probe_layout(label[keep], tab$Block[idx[keep]], tab$Row[idx[keep]],
                 tab$Column[idx[keep]], replicate = replicate,
                 arrangement = arrangement, aspect = aspect, gap = gap,
                 measured = TRUE,
                 source = sprintf("%s, matched on %s (%.1f%% of %d probes)",
                                  basename(file), key, 100 * rate, length(probes)))
}

# The table sits between markers in a SOFT file. Platform files run to
# hundreds of megabytes, so the header is located by streaming and only the
# table itself is parsed.
read_platform_table <- function(file) {
    con <- file(file, "r")
    on.exit(close(con))
    skip <- 0L
    header <- NULL
    repeat {
        line <- readLines(con, n = 1L, warn = FALSE)
        if (!length(line)) break
        skip <- skip + 1L
        if (grepl("^!platform_table_begin", line, ignore.case = TRUE)) {
            header <- readLines(con, n = 1L, warn = FALSE)
            break
        }
        if (grepl("\tBlock\t", line) && grepl("\tColumn\t|\tColumn$", line)) {
            header <- line
            skip <- skip - 1L
            break
        }
    }
    if (is.null(header) || !length(header))
        stop("`file` has no platform table.")
    tab <- utils::read.delim(file, skip = skip, quote = "", comment.char = "",
                             check.names = FALSE, stringsAsFactors = FALSE,
                             colClasses = "character")
    stop_row <- grep("^!", tab[[1]])
    if (length(stop_row)) tab <- tab[seq_len(stop_row[1] - 1L), , drop = FALSE]
    for (k in c("Block", "Row", "Column"))
        if (!is.null(tab[[k]])) tab[[k]] <- suppressWarnings(as.integer(tab[[k]]))
    drop <- Reduce(`|`, lapply(c("Block", "Row", "Column"), function(k)
        if (is.null(tab[[k]])) FALSE else is.na(tab[[k]])))
    if (!identical(drop, FALSE)) tab <- tab[!drop, , drop = FALSE]
    tab
}

#' Arrange probes on an illustrative grid when no coordinates exist
#'
#' @inheritParams probe_layout
#' @param block_size Spots across and down one block, as `c(across, down)`.
#' @param n_blocks Blocks to spread the probes over. Left `NULL`, the
#'   smallest number that holds them.
#' @return An `antibodyome_layout` with `measured = FALSE`.
#' @details Most deposited arrays publish intensities without the spot
#'   positions. This places the probes in the order given, filling each block
#'   row by row, which is deterministic but **is not where the probes were
#'   printed**. Spatial reading of such a figure is meaningless: neighbouring
#'   spots are neighbours in the matrix, not on the glass.
#'
#'   The object records this, and [plot.antibodyome_plate()] marks every
#'   figure drawn from it, because a figure outlives the console that warned
#'   about it.
#' @examples
#' l <- synthetic_layout(sprintf("probe%02d", 1:40), block_size = c(5, 4))
#' l
#' @export
synthetic_layout <- function(probes, block_size = c(16L, 16L), n_blocks = NULL,
                             arrangement = NULL, aspect = 3, gap = 2L) {
    probes <- check_ids(probes, "probes")
    if (!is.numeric(block_size) || length(block_size) != 2L ||
        anyNA(block_size) || any(block_size < 1))
        stop("`block_size` must be two positive numbers.")
    block_size <- as.integer(block_size)
    per <- prod(block_size)
    need <- ceiling(length(probes) / per)
    if (is.null(n_blocks)) n_blocks <- need
    if (n_blocks < need)
        stop("`n_blocks` must be at least ", need, " to hold ",
             length(probes), " probes.")
    i <- seq_along(probes) - 1L
    probe_layout(probes, block = i %/% per + 1L,
                 row = (i %% per) %/% block_size[1] + 1L,
                 column = (i %% per) %% block_size[1] + 1L,
                 replicate = 1L, arrangement = arrangement, aspect = aspect,
                 gap = gap, measured = FALSE,
                 source = "illustrative arrangement, not printed positions")
}

#' @export
print.antibodyome_layout <- function(x, ...) {
    cat("<antibodyome layout>\n")
    cat(sprintf("  %d probes in %d blocks of %d x %d, drawn %d x %d\n",
                length(x$probes), x$n_blocks, x$grid$block_width,
                x$grid$block_height, x$grid$width, x$grid$height))
    cat(sprintf("  blocks tiled %d across x %d down%s\n", x$arrangement[1],
                x$arrangement[2],
                if (prod(x$arrangement) > x$n_blocks)
                    sprintf(", %d places empty", prod(x$arrangement) - x$n_blocks)
                else ""))
    if (x$replicate > 1L)
        cat(sprintf("  %d spots printed per probe, drawn as the printed group\n",
                    x$replicate))
    if (!is.na(x$source)) cat("  source: ", x$source, "\n", sep = "")
    if (!x$measured)
        cat("  NOT measured positions: an illustrative arrangement.\n",
            "  Figures drawn from it are marked and must not be read spatially.\n",
            sep = "")
    invisible(x)
}
