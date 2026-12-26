# Drawing the array as it was printed. The arithmetic is not repeated here:
# every value comes from the reactivity object, so a figure cannot disagree
# with the test it illustrates.

plate_stages <- c("measured", "scaled", "centred", "call")

stage_label <- c(measured = "Measured value",
                 scaled = "Against the reference",
                 centred = "After centring the serum",
                 call = "Called reactive")

#' Lay one serum out on the printed array, stage by stage
#'
#' @param x An [call_reactivity()] result.
#' @param layout An [probe_layout()] object placing the probes. Probes the
#'   layout does not place are left blank; probes the layout places but the
#'   experiment lacks are blank too.
#' @param serum One serum, by name or row index.
#' @param measured Numeric matrix of the measurements `x` was computed from,
#'   needed only for the `"measured"` stage. Omitted, that stage is dropped.
#' @param stage Stages to build, in order: `"measured"` is the value as
#'   deposited, `"scaled"` divides the distance from the reference by its
#'   spread, `"centred"` removes the serum's own level, and `"call"` is the
#'   binary result. Defaults to all available.
#' @param limits Optional `c(low, high)` for the measured stage. Default
#'   trims to the 2nd and 99.5th percentiles of the serum.
#' @param z_limit Largest deviation the diverging scale resolves.
#' @return An `antibodyome_plate` object: one grid per stage, plus the
#'   layout, the serum, and the reference the reactivity object used.
#' @details The stages are not all the same kind of operation, and a figure
#'   that hides the difference teaches something false. `"measured"` to
#'   `"scaled"` is **not** a per-spot rescaling: the reference of a probe is
#'   estimated down its own column, over the sera named in `controls`, so
#'   what a spot becomes depends on every other serum. `"scaled"` to
#'   `"centred"` is per-serum, subtracting one number from the whole slide.
#'   Only `"centred"` to `"call"` acts on a spot alone.
#'
#'   Replicated probes are drawn as the printed group. A deposit that gives
#'   one value per probe gives the group one value, so the spots within it
#'   are identical by construction and their agreement says nothing about
#'   the measurement.
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(30 * 64), 30, 64,
#'             dimnames = list(paste0("s", 1:30), paste0("ag", 1:64)))
#' Y[1:15, 1:4] <- Y[1:15, 1:4] + 5
#' r <- call_reactivity(Y, controls = 16:30)
#' l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
#' v <- plate_view(r, l, serum = "s1", measured = Y)
#' v
#'
#' @seealso [plot.antibodyome_plate()] to draw it, [layout_from_gpl()] for
#'   real coordinates and [synthetic_layout()] when there are none.
#' @export
plate_view <- function(x, layout, serum, measured = NULL, stage = NULL,
                       limits = NULL, z_limit = 6) {
    if (!inherits(x, "antibodyome_reactivity"))
        stop("`x` must be a call_reactivity() result.")
    if (!inherits(layout, "antibodyome_layout"))
        stop("`layout` must be a probe_layout() object.")
    i <- resolve_rows(serum, x$z)
    if (length(i) != 1L) stop("`serum` must select exactly one serum.")

    have <- c("measured", "scaled", "centred", "call")
    if (is.null(measured)) have <- setdiff(have, "measured")
    if (!x$centered) have <- setdiff(have, "centred")
    if (is.null(stage)) stage <- have
    stage <- match.arg(stage, plate_stages, several.ok = TRUE)
    bad <- setdiff(stage, have)
    if (length(bad))
        stop("stage ", paste(sQuote(bad), collapse = ", "), " unavailable: ",
             if ("measured" %in% bad) "pass `measured` for the deposited values. "
             else "the reactivity object was not centred. ")

    if (!is.null(measured)) {
        measured <- as.matrix(measured)
        if (!identical(dim(measured), dim(x$z)) ||
            !identical(colnames(measured), colnames(x$z)))
            stop("`measured` must be the matrix `x` was computed from.")
    }
    # centred + shift recovers the state before the serum's level was
    # removed; nothing is re-derived from the measurements.
    zc <- x$z[i, ]
    zs <- if (x$centered) zc + x$shift[i] else zc
    values <- list(measured = if (!is.null(measured)) measured[i, ],
                   scaled = zs, centred = if (x$centered) zc else NULL,
                   call = x$calls[i, ])

    if (is.null(limits) && "measured" %in% stage)
        limits <- unname(stats::quantile(values$measured, c(0.02, 0.995),
                                         na.rm = TRUE))
    panels <- lapply(stage, function(s) {
        v <- values[[s]]
        list(stage = s, label = unname(stage_label[s]),
             grid = layout_grid(layout, v[layout$probes]),
             limits = switch(s, measured = limits, call = c(0, 1),
                             c(-z_limit, z_limit)))
    })
    names(panels) <- stage

    structure(list(panels = panels, layout = layout,
                   serum = rownames(x$z)[i], n_calls = sum(x$calls[i, ]),
                   n_probes = length(intersect(layout$probes, colnames(x$z))),
                   threshold = x$threshold, n_controls = x$n_controls,
                   shift = if (x$centered) unname(x$shift[i]) else NA_real_,
                   measured_layout = layout$measured),
              class = "antibodyome_plate")
}

# Place values on the drawing grid, repeating each probe across the spots it
# was printed on. Unplaced positions stay NA and are drawn as bare glass.
layout_grid <- function(layout, values) {
    M <- matrix(NA_real_, layout$grid$height, layout$grid$width)
    v <- as.numeric(values)
    for (k in seq_len(layout$replicate))
        M[cbind(layout$grid$y, layout$grid$x + k - 1L)] <- v
    M
}

#' @export
print.antibodyome_plate <- function(x, ...) {
    cat("<antibodyome plate>\n")
    cat(sprintf("  serum %s: %d calls over %d placed probes, z > %g\n",
                x$serum, x$n_calls, x$n_probes, x$threshold))
    cat(sprintf("  reference from %d sera\n", x$n_controls))
    if (!is.na(x$shift))
        cat(sprintf("  level removed by centring: %+.2f\n", x$shift))
    cat("  stages: ", paste(names(x$panels), collapse = " -> "), "\n", sep = "")
    if (!x$measured_layout)
        cat("  ILLUSTRATIVE layout: positions are not where probes were printed.\n")
    invisible(x)
}

## ---- colour ----------------------------------------------------------------

clamp01 <- function(v) pmin(pmax(v, 0), 1)

# Single-hue ramp standing in for the scanner. Lightness carries the value,
# so it survives being read in greyscale or by a colourblind reader; the hue
# is the field's idiom and nothing is encoded by it.
ramp_fluorescence <- function(v, limits, hue = "green") {
    u <- clamp01((v - limits[1]) / diff(limits))
    if (identical(hue, "blue"))
        grDevices::rgb(clamp01(1.6 * u - 0.75), clamp01(1.45 * u - 0.55),
                       clamp01(1.25 * u))
    else
        grDevices::rgb(clamp01(1.45 * u - 0.55), clamp01(1.25 * u),
                       clamp01(1.6 * u - 0.75))
}

# Diverging, neutral at zero. Blue against red stays separable under the
# common colour vision deficiencies, which green against red does not.
ramp_diverging <- function(v, limits) {
    u <- pmin(pmax(v / max(abs(limits)), -1), 1)
    n <- pmax(-u, 0); p <- pmax(u, 0)
    grDevices::rgb(clamp01(0.64 + 0.34 * p - 0.36 * n),
                   clamp01(0.64 - 0.32 * p - 0.20 * n),
                   clamp01(0.64 - 0.40 * p + 0.28 * n))
}

ramp_call <- function(v, limits) ifelse(v > 0, "#0B0B0B", "#E6E6E0")

stage_ramp <- function(stage, hue) switch(stage,
    measured = function(v, lim) ramp_fluorescence(v, lim, hue),
    call = ramp_call, ramp_diverging)

#' Which block holds a probe
#'
#' @param layout An [probe_layout()] object.
#' @param probes Probe identifiers. Defaults to all of them.
#' @return Named integer vector of block numbers, for passing to the `zoom`
#'   argument of [plot.antibodyome_plate()].
#' @examples
#' l <- synthetic_layout(sprintf("p%02d", 1:40), block_size = c(5, 4))
#' probe_block(l, c("p03", "p25"))
#' @export
probe_block <- function(layout, probes = NULL) {
    if (!inherits(layout, "antibodyome_layout"))
        stop("`layout` must be a probe_layout() object.")
    if (is.null(probes)) probes <- layout$probes
    j <- match(probes, layout$probes)
    if (anyNA(j))
        stop("the layout does not place ",
             paste(sQuote(probes[is.na(j)]), collapse = ", "), ".")
    stats::setNames(layout$block[j], probes)
}

#' Draw the scale a stage was painted with
#'
#' @param x An [plate_view()] object.
#' @param stage One stage of the view.
#' @inheritParams plot.antibodyome_plate
#' @param at Values to tick. Default is the ends and the middle, plus the
#'   calling threshold for the scaled and centred stages.
#' @param title Heading, or `NULL` for the stage's own label.
#' @return `NULL`, invisibly. Called for the key it draws in the current
#'   plotting region.
#' @details The limits come from the view, so the key cannot disagree with
#'   the figure it explains. The call stage has no continuous scale and is
#'   drawn as two swatches.
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(30 * 64), 30, 64,
#'             dimnames = list(paste0("s", 1:30), paste0("ag", 1:64)))
#' r <- call_reactivity(Y, controls = 16:30)
#' v <- plate_view(r, synthetic_layout(colnames(Y), block_size = c(8, 8)),
#'                 serum = "s1", measured = Y)
#' op <- graphics::par(mfrow = c(1, 2))
#' plot(v, stage = "centred")
#' plate_legend(v, "centred")
#' graphics::par(op)
#' @export
plate_legend <- function(x, stage, hue = c("green", "blue"), at = NULL,
                         title = NULL) {
    if (!inherits(x, "antibodyome_plate"))
        stop("`x` must be a plate_view() object.")
    hue <- match.arg(hue)
    if (length(stage) != 1L || !stage %in% names(x$panels))
        stop("`stage` must name one stage the view holds.")
    panel <- x$panels[[stage]]
    graphics::plot.new()
    graphics::plot.window(c(0, 1), c(0, 1))
    if (identical(stage, "call")) {
        graphics::rect(c(0.16, 0.56), 0.46, c(0.21, 0.61), 0.70,
                       col = c("#0B0B0B", "#E6E6E0"),
                       border = c(NA, "grey65"))
        graphics::text(c(0.23, 0.63), 0.58, c("called", "not called"),
                       adj = 0, cex = 0.68, col = "grey25")
    } else {
        lim <- panel$limits
        u <- seq(lim[1], lim[2], length.out = 256)
        graphics::rasterImage(
            grDevices::as.raster(matrix(stage_ramp(stage, hue)(u, lim), 1)),
            0.12, 0.44, 0.88, 0.72)
        graphics::rect(0.12, 0.44, 0.88, 0.72, border = "grey55", lwd = 0.6)
        if (is.null(at)) {
            at <- c(lim[1], mean(lim), lim[2])
            if (stage != "measured" && x$threshold < lim[2])
                at <- sort(c(at, x$threshold))
        }
        at <- at[at >= lim[1] & at <= lim[2]]
        graphics::text(0.12 + 0.76 * (at - lim[1]) / diff(lim), 0.26,
                       format(at, digits = 2, trim = TRUE), cex = 0.64,
                       col = "grey25")
    }
    graphics::text(0.5, 0.90, if (is.null(title)) panel$label else title,
                   cex = 0.70, col = "grey25")
    invisible(NULL)
}

#' Draw the array
#'
#' @param x An [plate_view()] object.
#' @param stage Stages to draw. Defaults to all the view holds.
#' @param hue Ramp for the measured stage: `"green"` reads as a fluorescence
#'   scan, `"blue"` suits print. Both vary in lightness, so neither relies on
#'   hue to carry the value.
#' @param mark Probes to ring, by name. Their symbols are written beside them.
#' @param zoom One block to enlarge instead of the whole slide, or `NULL`.
#' @param glass Background of the unprinted slide.
#' @param title Heading of each panel, recycled over `stage`, or `NULL` for
#'   the stage's own label. A figure for a document is written in that
#'   document's language, and the panels of one figure often differ by
#'   something other than the stage.
#' @param sub Line under each heading, recycled over `stage`, or `NULL` for
#'   the block or probe count. Pass `""` to drop it.
#' @param ... Passed to [graphics::par()] for the panels.
#' @return `x`, invisibly. Called for the figure.
#' @details A view built on an illustrative layout is drawn with a tinted
#'   ground and a standing caption, because a figure is cropped into talks
#'   and outlives the console that warned about it.
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(30 * 64), 30, 64,
#'             dimnames = list(paste0("s", 1:30), paste0("ag", 1:64)))
#' Y[1:15, 1:4] <- Y[1:15, 1:4] + 5
#' r <- call_reactivity(Y, controls = 16:30)
#' v <- plate_view(r, synthetic_layout(colnames(Y), block_size = c(8, 8)),
#'                 serum = "s1", measured = Y)
#' op <- graphics::par(mfrow = c(1, 3))
#' plot(v, mark = "ag1")
#' graphics::par(op)
#' @export
plot.antibodyome_plate <- function(x, stage = NULL, hue = c("green", "blue"),
                                   mark = NULL, zoom = NULL,
                                   glass = "#F8F8F5", title = NULL,
                                   sub = NULL, ...) {
    hue <- match.arg(hue)
    if (is.null(stage)) stage <- names(x$panels)
    bad <- setdiff(stage, names(x$panels))
    if (length(bad))
        stop("the view holds no stage ", paste(sQuote(bad), collapse = ", "), ".")
    lay <- x$layout
    if (!is.null(mark)) {
        miss <- setdiff(mark, lay$probes)
        if (length(miss))
            stop("the layout does not place ", paste(sQuote(miss), collapse = ", "), ".")
    }
    win <- block_window(lay, zoom)
    if (length(list(...))) {
        op <- graphics::par(...)
        on.exit(graphics::par(op), add = TRUE)
    }
    # One label per panel, recycled, so a figure whose panels differ by
    # reference rather than by stage can say so on each of them.
    pick <- function(v, i) if (is.null(v)) NULL else v[[(i - 1L) %% length(v) + 1L]]
    for (i in seq_along(stage))
        draw_panel(x, x$panels[[stage[i]]], win, hue, mark, glass,
                   pick(title, i), pick(sub, i))
    invisible(x)
}

# Rows and columns of the drawing grid a panel shows.
block_window <- function(layout, zoom) {
    if (is.null(zoom)) return(list(x = c(1L, layout$grid$width),
                                   y = c(1L, layout$grid$height), block = NA))
    if (!is.numeric(zoom) || length(zoom) != 1L || zoom < 1 ||
        zoom > layout$n_blocks)
        stop("`zoom` must be one block number between 1 and ", layout$n_blocks, ".")
    bx <- (as.integer(zoom) - 1L) %% layout$arrangement[1]
    by <- (as.integer(zoom) - 1L) %/% layout$arrangement[1]
    list(x = bx * (layout$grid$block_width + layout$gap) + c(1L, layout$grid$block_width),
         y = by * (layout$grid$block_height + layout$gap) + c(1L, layout$grid$block_height),
         block = as.integer(zoom))
}

draw_panel <- function(x, panel, win, hue, mark, glass,
                       title = NULL, sub = NULL) {
    M <- panel$grid[win$y[1]:win$y[2], win$x[1]:win$x[2], drop = FALSE]
    ground <- if (x$measured_layout) glass else "#FBF3E7"
    img <- matrix(ground, nrow(M), ncol(M))
    ok <- !is.na(M)
    if (any(ok)) img[ok] <- stage_ramp(panel$stage, hue)(M[ok], panel$limits)
    graphics::plot.new()
    graphics::plot.window(c(0.5, ncol(M) + 0.5), c(nrow(M) + 0.5, 0.5),
                          asp = 1, xaxs = "i", yaxs = "i")
    graphics::rasterImage(grDevices::as.raster(img), 0.5, nrow(M) + 0.5,
                          ncol(M) + 0.5, 0.5, interpolate = FALSE)
    if (!x$measured_layout) {
        graphics::rect(0.5, 0.5, ncol(M) + 0.5, nrow(M) + 0.5,
                       border = "#B4791E", lwd = 2, lty = 2)
        graphics::mtext("illustrative layout, not printed positions", side = 1,
                        line = 0.2, cex = 0.62, col = "#B4791E")
    }
    if (length(mark)) {
        j <- match(mark, x$layout$probes)
        gx <- x$layout$grid$x[j] - win$x[1] + 1
        gy <- x$layout$grid$y[j] - win$y[1] + 1
        inside <- gx >= 1 & gx <= ncol(M) & gy >= 1 & gy <= nrow(M)
        if (any(inside)) {
            w <- x$layout$replicate
            graphics::rect(gx[inside] - 0.6, gy[inside] - 0.6,
                           gx[inside] + w - 0.4, gy[inside] + 0.6,
                           border = "#D4312E", lwd = 1.8, xpd = NA)
            # Near the top edge the caption would land in the title, so the
            # label drops below the spot instead.
            above <- gy[inside] > 2.5
            graphics::text(gx[inside] + w / 2 - 0.5,
                           gy[inside] + ifelse(above, -1.7, 1.9),
                           mark[inside], col = "#D4312E", cex = 0.7,
                           font = 2, xpd = NA)
        }
    }
    caption <- if (!is.null(sub)) sub else
        if (is.na(win$block)) sprintf("%d probes", x$n_probes) else
        sprintf("block %d of %d", win$block, x$layout$n_blocks)
    # The stage names its own panel unless the caller names it. A figure for
    # a document is written in that document's language, and panels of one
    # figure often differ by something other than the stage.
    graphics::mtext(if (is.null(title)) panel$label else title, side = 3,
                    line = 1.1, adj = 0, cex = 0.92, font = 2)
    if (nzchar(caption))
        graphics::mtext(caption, side = 3, line = 0.15, adj = 0, cex = 0.68,
                        col = "grey35")
    invisible(NULL)
}
