qc_labels <- function(x, key) {
    z <- as.character(metadata_value(x, key))
    if (anyNA(z) || any(!nzchar(trimws(z)))) stop("Missing technical identifiers.")
    z
}

qc_correlation <- function(a, b) {
    keep <- is.finite(a) & is.finite(b)
    if (sum(keep) < 3L || length(unique(a[keep])) < 2L ||
        length(unique(b[keep])) < 2L) return(NA_real_)
    stats::cor(a[keep], b[keep], method = "spearman")
}

batch_summary <- function(x, level, group, batch, run_order) {
    if (is.null(batch) && is.null(run_order)) return(NULL)
    id <- if (is.null(batch)) rep("all", length(level)) else qc_labels(x, batch)
    position <- metadata_value(x, run_order)
    if (!is.null(position) && (!is.numeric(position) || any(!is.finite(position))))
        stop("run_order must contain finite numeric values.")
    do.call(rbind, lapply(unique(id), function(key) {
        ix <- which(id == key)
        out <- data.frame(batch = key, n = length(ix),
                          measured = sum(is.finite(level[ix])),
                          median = stats::median(level[ix], na.rm = TRUE))
        if (!is.null(group)) {
            out$cases <- sum(group[ix] == 1)
            out$controls <- sum(group[ix] == 0)
            out$mixed <- out$cases > 0 && out$controls > 0
        }
        if (!is.null(position)) {
            out$order_rho <- qc_correlation(position[ix], level[ix])
            if (!is.null(group))
                out$group_order_rho <- qc_correlation(position[ix], group[ix])
        }
        out
    }))
}

replicate_summary <- function(x, replicates) {
    if (is.null(replicates)) return(NULL)
    id <- qc_labels(x, replicates)
    y <- x$intensities
    groups <- split(seq_along(id), id)
    rows <- lapply(groups[lengths(groups) > 1L], function(ix) {
        pairs <- utils::combn(ix, 2L)
        do.call(rbind, lapply(seq_len(ncol(pairs)), function(j) {
            i <- pairs[1L, j]
            k <- pairs[2L, j]
            a <- y[i, ]
            b <- y[k, ]
            data.frame(replicate_id = id[i], first = rownames(y)[i],
                       second = rownames(y)[k], observed = sum(!is.na(a) & !is.na(b)),
                       rho = qc_correlation(a, b),
                       median_abs_diff = stats::median(abs(a - b), na.rm = TRUE))
        }))
    })
    if (!length(rows))
        return(data.frame(replicate_id = character(), first = character(),
                          second = character(), observed = integer(), rho = numeric(),
                          median_abs_diff = numeric()))
    do.call(rbind, unname(rows))
}

#' @export
print.antibodyome_qc <- function(x, ...) {
    cat(nrow(x$samples), "samples,", nrow(x$probes), "probes,",
        sum(x$samples$missing), "missing measurements\n")
    cat("Constant probes:", sum(x$probes$constant, na.rm = TRUE),
        " | Insufficient measurements:", sum(is.na(x$probes$constant)), "\n")
    if (!is.null(x$blocks))
        cat("Mixed design blocks:", sum(x$blocks$mixed), "of", nrow(x$blocks), "\n")
    if (!is.null(x$batches$mixed) && !any(x$batches$mixed))
        cat("No within-batch comparison. Group and batch cannot be separated.\n")
    invisible(x)
}

#' @export
plot.antibodyome_qc <- function(x, type = c("level", "missing"), ...) {
    type <- match.arg(type)
    d <- x$samples
    ordered <- !is.null(d$run_order)
    pos <- if (ordered) d$run_order else seq_len(nrow(d))
    level <- type == "level"
    value <- if (level) d$median else d$missing / (d$missing + d$observed)
    if (!any(is.finite(value))) stop("No sample medians available. Plot missingness.")
    palette <- c("#166D74", "#AC4920")
    args <- list(x = pos, y = value, xlab = if (ordered) "Processing order" else "Input row",
                 ylab = if (level) "Sample median" else "Missing fraction",
                 pch = 16, col = if (is.null(d$group)) palette[1] else palette[1 + d$group])
    dots <- list(...)
    do.call(graphics::plot, utils::modifyList(args, dots))
    if (is.null(dots$col) && !is.null(d$group))
        graphics::legend("topright", c("Control", "Case"), col = palette,
                         pch = if (is.null(dots$pch)) 16 else dots$pch, bty = "n")
    invisible(d)
}

panel_coverage <- function(symbols, sets) {
    if (is.null(sets)) return(NULL)
    if (!is.list(sets) || !length(sets)) stop("Supply a named list of sets.")
    check_ids(names(sets), "Set names")
    do.call(rbind, lapply(names(sets), function(key) {
        targets <- unique(sets[[key]])
        check_ids(targets, "Set symbols")
        found <- sum(targets %in% symbols)
        data.frame(set = key, requested = length(targets), matched = found,
                   fraction = found/length(targets), probes = sum(symbols %in% targets))
    }))
}
