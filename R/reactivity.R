# The reference defines what counts as an outlier. It can be a control
# panel for descriptive work or all sera for label-blind calls.

#' Call Reactivity on an Autoantibody Array
#'
#' Converts array intensities into a robust z-score against the controls and
#' a binary reactivity call, with each serum centred on its own median so
#' that the serum's global level does not enter the call.
#'
#' @param Y Numeric matrix, samples x antigens, with column names. Values on
#'   a log scale; raw intensities should be logged first.
#' @param controls Rows of `Y` forming the reference. A logical vector of length
#'   `nrow(Y)`, an integer vector of row indices, or a character vector of row
#'   names.
#' @param threshold Numeric. A serum is called reactive to an antigen when its
#'   centred z exceeds this. Default 3.
#' @param mad_floor Numeric in (0, 1). The scale of each antigen is floored at
#'   this quantile of the positive scale estimates, to stop near-constant
#'   controls manufacturing large z-scores. Default 0.10. Set to 0 to disable.
#' @param center Logical. Subtract each serum's median z, removing its global
#'   reactivity level. Default `TRUE`. See Details before changing it.
#'
#' @details
#' The z-score of serum \eqn{i} on antigen \eqn{j} is
#' \deqn{z_{ij} = (y_{ij} - \mathrm{median}_j^{ctrl}) / s_j,}
#' with \eqn{s_j} the median absolute deviation of the controls on antigen
#' \eqn{j}, floored as described above, followed by subtraction of
#' \eqn{\mathrm{median}_j z_{ij}} over antigens when `center = TRUE`.
#'
#' Per-serum centring retains variation in the number of positive calls.
#' Missing values count as zero calls. Supply complete measurements for
#' inference. Control-derived calls depend on case labels if controls
#' are selected by group. See [blocked_test()] for an alternative.
#'
#' @return An object of class `antibodyome_reactivity`: a list with `z`, the
#'   matrix of centred z-scores; `calls`, the 0/1 reactivity matrix;
#'   `richness`, the per-serum count of reactivities; `location` and `scale`,
#'   the per-antigen reference and its floored spread; `shift`, the per-serum
#'   median z that centring removes, which is the serum's global level;
#'   `floored`, which antigens the floor bound, and `n_floored`, how many;
#'   `is_control`, which sera set the scale, kept so that [coordination()]
#'   can default to them; and `call` of the matched call. Keeping `location`
#'   and `shift` lets [plate_view()] show the state before centring without
#'   recomputing the reference.
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(40 * 100), 40, 100,
#'             dimnames = list(paste0("s", 1:40), paste0("ag", 1:100)))
#' Y[1:20, 1:5] <- Y[1:20, 1:5] + 4          # twenty reactive sera
#' r <- call_reactivity(Y, controls = 21:40)
#' r
#' head(r$richness)
#'
#' @seealso [kernel_test()], which consumes this object, and
#'   [disjoint_partition()], which supplies the sets it tests.
#' @export
call_reactivity <- function(Y, controls, threshold = 3, mad_floor = 0.10,
                            center = TRUE) {
    Y <- as.matrix(Y)
    if (!is.numeric(Y)) stop("`Y` must be a numeric matrix.")
    if (is.null(colnames(Y))) stop("`Y` must have column names (antigens).")
    if (anyDuplicated(colnames(Y)))
        warning("`Y` has duplicated column names; sets will match all of them.")
    idx <- resolve_rows(controls, Y)
    if (length(idx) < 3L)
        stop("need at least 3 controls to estimate a scale; got ", length(idx))
    if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold))
        stop("`threshold` must be a single number.")
    if (!is.numeric(mad_floor) || length(mad_floor) != 1L ||
        is.na(mad_floor) || mad_floor < 0 || mad_floor >= 1)
        stop("`mad_floor` must be a single number in [0, 1).")

    C <- Y[idx, , drop = FALSE]
    loc <- apply(C, 2, stats::median, na.rm = TRUE)
    scl <- apply(C, 2, stats::mad, na.rm = TRUE)

    floored <- rep(FALSE, ncol(Y))
    names(floored) <- colnames(Y)
    n_floored <- 0L
    if (mad_floor > 0) {
        pos <- scl[is.finite(scl) & scl > 0]
        if (!length(pos))
            stop("every antigen has zero spread among the controls; ",
                 "check that `controls` indexes the right rows.")
        floor_at <- unname(stats::quantile(pos, mad_floor, na.rm = TRUE))
        floored[] <- !is.finite(scl) | scl < floor_at
        n_floored <- sum(floored)
        scl <- pmax(scl, floor_at)
        scl[!is.finite(scl)] <- floor_at
    } else if (any(scl <= 0, na.rm = TRUE)) {
        warning("some antigens have zero spread among the controls and ",
                "`mad_floor = 0`; their z-scores are not finite.")
    }

    z <- sweep(sweep(Y, 2, loc, "-"), 2, scl, "/")
    # The shift is the serum's own level, removed from the call and kept
    # because it is a quantity in its own right: breadth and level are
    # separate axes, and a figure that shows the steps needs the state
    # before centring without recomputing it.
    shift <- apply(z, 1, stats::median, na.rm = TRUE)
    if (center) z <- z - shift
    calls <- (z > threshold) * 1L
    calls[is.na(calls)] <- 0L
    dimnames(calls) <- dimnames(z)

    is_control <- logical(nrow(Y))
    is_control[idx] <- TRUE
    names(is_control) <- rownames(Y)

    structure(list(z = z, calls = calls, richness = rowSums(calls),
                   location = loc, scale = scl, shift = shift,
                   floored = floored, n_floored = n_floored,
                   threshold = threshold, centered = center,
                   is_control = is_control, n_controls = length(idx),
                   call = match.call()),
              class = "antibodyome_reactivity")
}

#' Select Sera from a Reactivity Object
#'
#' Subsets the sera of an `antibodyome_reactivity` object, keeping every
#' antigen. The usual reason is to form one arm of a comparison, such as the
#' cases and controls of one cohort, from calls made once on the whole array.
#'
#' @param x An `antibodyome_reactivity` object.
#' @param i Rows (sera) to keep: logical, index or name.
#' @param j Not accepted. Antigens cannot be dropped here; see Details.
#' @param ... Not used.
#'
#' @details
#' The original scaling is retained when subsetting. For separate
#' cohort references, split the raw matrix before calling this function.
#' Restrict sets instead of dropping probes to preserve total counts.
#'
#' @return An `antibodyome_reactivity` object with the selected sera.
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(40 * 30), 40, 30,
#'             dimnames = list(paste0("s", 1:40), paste0("ag", 1:30)))
#' r <- call_reactivity(Y, controls = 21:40)
#' r[c(1:10, 21:30), ]
#'
#' @export
`[.antibodyome_reactivity` <- function(x, i, j, ...) {
    if (!missing(j))
        stop("antigens cannot be dropped from a reactivity object, because ",
             "the reactivity count across the whole array is the nuisance ",
             "the score tests condition on. Subset the antigen sets instead.",
             call. = FALSE)
    if (missing(i)) return(x)
    keep <- resolve_rows(i, x$z)
    x$z <- x$z[keep, , drop = FALSE]
    x$calls <- x$calls[keep, , drop = FALSE]
    x$richness <- x$richness[keep]
    x$shift <- x$shift[keep]
    x$is_control <- x$is_control[keep]
    x$n_controls <- sum(x$is_control)
    x
}

#' @export
print.antibodyome_reactivity <- function(x, ...) {
    cat("<antibodyome reactivity>\n")
    cat(sprintf("  %d sera x %d antigens, %d controls set the scale\n",
                nrow(x$z), ncol(x$z), x$n_controls))
    cat(sprintf("  call: z > %g%s\n", x$threshold,
                if (x$centered) ", each serum centred on its median z" else
                    ", NOT centred"))
    if (x$n_floored)
        cat(sprintf("  scale floored for %d of %d antigens\n",
                    x$n_floored, ncol(x$z)))
    q <- stats::quantile(x$richness, c(0, 0.5, 1))
    cat(sprintf("  reactivities per serum: min %.0f, median %.0f, max %.0f\n",
                q[1], q[2], q[3]))
    if (!x$centered)
        cat("  note: without centring the serum's global level enters ",
            "every call\n", sep = "")
    invisible(x)
}

# Rows given as logical, index or name, checked rather than trusted.
resolve_rows <- function(rows, Y) {
    n <- nrow(Y)
    if (is.logical(rows)) {
        if (length(rows) != n)
            stop("logical `controls` must have length nrow(Y) = ", n)
        return(which(rows & !is.na(rows)))
    }
    if (is.character(rows)) {
        if (is.null(rownames(Y)))
            stop("`controls` given by name but `Y` has no row names.")
        miss <- setdiff(rows, rownames(Y))
        if (length(miss))
            stop("`controls` not found in rownames(Y): ",
                 paste(utils::head(miss, 5), collapse = ", "))
        return(match(rows, rownames(Y)))
    }
    if (is.numeric(rows)) {
        rows <- as.integer(rows)
        if (any(is.na(rows)) || any(rows < 1L) || any(rows > n))
            stop("`controls` has indices outside 1:", n)
        return(rows)
    }
    stop("`controls` must be logical, numeric or character.")
}
