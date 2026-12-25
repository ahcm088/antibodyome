#' Antigen-Set Burden as a Rate Ratio
#'
#' Fits a negative binomial model to the number of reactivities each serum
#' has within an antigen set, offset by the serum's total, and reports the
#' rate ratio between groups with a likelihood ratio test.
#'
#' @param object An `antibodyome_reactivity` object from [call_reactivity()],
#'   or a 0/1 matrix of reactivity calls, samples x antigens.
#' @param sets A named list of character vectors of antigen symbols, such as
#'   [disjoint_partition()] or [antigen_sets()] returns.
#' @param group The outcome, length `nrow(object)`. A logical vector, a 0/1
#'   vector, or a two-level factor, in which case the **second** level is the
#'   group of interest and the first is the reference the ratio is taken
#'   against. Use [stats::relevel()] to choose it.
#' @param covariates Optional data frame of covariates to adjust for. Entered
#'   as they are, so a factor stays a factor. Constant columns are dropped.
#' @param symbols Character vector naming the antigen of each column, in
#'   column order. Default `NULL` uses the column names.
#' @param relative Logical. `TRUE`, the default, offsets by the serum's total
#'   reactivity, so the coefficient is a ratio of shares. `FALSE` drops the
#'   offset and adjusts for the array-wide reactivity level as a covariate
#'   instead, so the coefficient is a ratio of counts.
#' @param min_present Integer. Sets with fewer than this many antigens on the
#'   array are not tested. Default 10.
#'
#' @details
#' For set \eqn{S} and serum \eqn{i}, with \eqn{n_{iS}} the reactivities in
#' the set and \eqn{T_i} the reactivities on the whole array,
#' \deqn{n_{iS} \sim \mathrm{NB}(\mu_i, \theta), \quad
#'       \log \mu_i = \alpha + \beta\,g_i + x_i'\gamma + \log(T_i + 1),}
#' and \eqn{\exp(\beta)} is the reported rate ratio. The p-value is a
#' likelihood ratio test against the same model without \eqn{g}, on one
#' degree of freedom, and the interval is the Wald interval on
#' \eqn{\hat\beta}.
#'
#' The `+ 1` in the offset keeps a serum with no reactivity at all in the
#' model rather than dropping it.
#'
#' ## What the offset assumes
#'
#' Entering \eqn{\log(T + 1)} as an offset fixes its coefficient at 1, which
#' asserts that the count in a set is proportional to how broad the serum's
#' repertoire is. Where that fails the model manufactures depletion: on
#' constructed data with one enriched set and one untouched set, the
#' untouched set returns a rate ratio of 0.62 at `p_lrt` 0.008 while its
#' counts are 65 against 60. [kernel_test()] is not exposed to this, because
#' the count it conditions on is the count *outside* the set and its
#' coefficient is estimated rather than asserted.
#'
#' Median free coefficients were 1.067 in SLE and 1.139 in APS1.
#' In SLE 22.4% of sets differed from one after BH adjustment.
#' Inspect [offset_check()] and sensitivity of individual estimates.
#'
#' Sets whose fit does not converge are left out of the result, and the
#' number left out is reported. Sets where one group has no reactivity in the
#' set at all are kept with `separation = TRUE`: the test is still
#' interpretable, the rate ratio and its interval are not.
#'
#' @return A data frame of class `antibodyome_burden`, one row per set that
#'   could be fitted, ordered by p-value, with columns `set`, `n_antigens`,
#'   `total_hits`, `hits_ref` and `hits_alt` by group, `separation`, the rate
#'   ratio `rr` with Wald bounds `lo` and `hi`, the likelihood ratio p-value
#'   `p_lrt`, and its Benjamini-Hochberg adjustment `p_bh`. A `term` column
#'   is added when `sets` carries annotation from [antigen_sets()].
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(60 * 60), 60, 60,
#'             dimnames = list(NULL, paste0("ag", 1:60)))
#' Y[1:30, 1:10] <- Y[1:30, 1:10] + 4
#' r <- call_reactivity(Y, controls = 31:60)
#' sets <- list(hit = paste0("ag", 1:10), null = paste0("ag", 11:20))
#' burden_test(r, sets, group = rep(c(1, 0), each = 30))
#'
#' @seealso [kernel_test()], which tests the same sets without assuming the
#'   antigens of a set act in one direction.
#' @export
burden_test <- function(object, sets, group, covariates = NULL,
                        symbols = NULL, relative = TRUE, min_present = 10L) {
    Z <- resolve_calls(object, "count")$calls
    n <- nrow(Z)
    symbols <- resolve_symbols(symbols, Z)
    y <- resolve_group(group, n)
    if (!is.logical(relative) || length(relative) != 1L || is.na(relative))
        stop("`relative` must be TRUE or FALSE.")
    min_present <- as.integer(min_present)
    if (is.na(min_present) || min_present < 1L)
        stop("`min_present` must be >= 1.")
    if (!is.list(sets) || !length(sets)) stop("`sets` must be a non-empty list.")
    if (is.null(names(sets)) || anyDuplicated(names(sets)))
        stop("`sets` must have unique names.")

    cov_df <- burden_covariates(covariates, n)
    total <- rowSums(Z)
    off <- if (relative) log(total + 1) else rep(0, n)
    if (!relative) {
        am <- rowMeans(Z)
        cov_df <- if (is.null(cov_df)) data.frame(.am = am)
                  else cbind(cov_df, .am = am)
    }
    g <- factor(y, levels = c(0L, 1L))

    rows <- lapply(names(sets), function(nm) {
        idx <- which(symbols %in% sets[[nm]])
        if (length(idx) < min_present) return(NULL)
        cnt <- rowSums(Z[, idx, drop = FALSE])
        if (sum(cnt) == 0) return(NULL)
        o <- nb_one(cnt, g, cov_df, off)
        if (is.null(o)) return(NULL)
        byg <- tapply(cnt, g, sum)
        data.frame(set = nm, n_antigens = length(idx), total_hits = sum(cnt),
                   hits_ref = unname(byg[1]), hits_alt = unname(byg[2]),
                   separation = any(byg == 0),
                   rr = o$rr, lo = o$lo, hi = o$hi, p_lrt = o$p_lrt,
                   stringsAsFactors = FALSE)
    })
    n_fitted <- sum(!vapply(rows, is.null, logical(1)))
    n_eligible <- sum(vapply(names(sets), function(nm) {
        idx <- which(symbols %in% sets[[nm]])
        length(idx) >= min_present && sum(Z[, idx, drop = FALSE]) > 0
    }, logical(1)))
    res <- do.call(rbind, rows)
    if (is.null(res))
        stop("no set could be fitted. Either none has ", min_present,
             " antigens on the array with a reactivity call, or every fit ",
             "failed to converge.")
    if (n_fitted < n_eligible)
        warning(n_eligible - n_fitted, " of ", n_eligible,
                " eligible sets are missing from the result because the ",
                "negative binomial fit did not converge.", call. = FALSE)

    info <- attr(sets, "terms")
    if (!is.null(info) && all(c("GOID", "TERM") %in% names(info)))
        res$term <- info$TERM[match(res$set, info$GOID)]
    res$p_bh <- stats::p.adjust(res$p_lrt, "BH")
    res <- res[order(res$p_lrt), , drop = FALSE]
    rownames(res) <- NULL
    structure(res, relative = relative, n_sets = length(sets), n_samples = n,
              n_dropped = n_eligible - n_fitted,
              class = c("antibodyome_burden", "data.frame"))
}

#' @export
print.antibodyome_burden <- function(x, n = 6L, ...) {
    cat(sprintf("<antibodyome burden> %d of %d sets fitted on %d sera\n",
                nrow(x), attr(x, "n_sets"), attr(x, "n_samples")))
    cat(sprintf("  %s\n", if (isTRUE(attr(x, "relative")))
        "rate ratio of shares, offset by the serum's total reactivity" else
        "rate ratio of counts, adjusted for the array-wide level"))
    cat(sprintf("  BH < 0.05: %d%s\n", sum(x$p_bh < 0.05),
                if (any(x$separation)) sprintf(", %d separated",
                                               sum(x$separation)) else ""))
    show <- c("set", "n_antigens", "rr", "p_lrt", "p_bh")
    print(utils::head(as.data.frame(x)[, show, drop = FALSE], n))
    if (nrow(x) > n) cat(sprintf("  ... %d more\n", nrow(x) - n))
    invisible(x)
}


#' Is the Offset's Unit Coefficient What the Data Would Choose?
#'
#' Refits each set with the serum's total reactivity as a free covariate
#' instead of as an offset, and reports the coefficient the data chose.
#' [burden_test()] asserts that coefficient is 1; this says whether that is
#' close to true on your array.
#'
#' @inheritParams burden_test
#'
#' @details
#' The Wald test compares the log-total coefficient with one. Lack
#' of rejection is inconclusive when intervals are wide. Check individual
#' slopes and the effect of freeing them on the group contrast.
#'
#' For reference, the two arrays this package was built from gave a median
#' coefficient of 1.067 over 125 SLE sets and 1.139 over 485 APS1 sets, with
#' 22% and 0.4% of sets distinguishing it from 1 after correction.
#'
#' @return A data frame of class `antibodyome_offset_check`, one row per set,
#'   with `set`, the coefficient `b_logT` and its standard error, `p_unit`
#'   testing it against 1, and the rate ratio and p-value from each fit:
#'   `rr_fixed` and `p_fixed` as [burden_test()] reports them, `rr_free` and
#'   `p_free` with the coefficient estimated.
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(60 * 60), 60, 60,
#'             dimnames = list(NULL, paste0("ag", 1:60)))
#' Y[1:30, 1:10] <- Y[1:30, 1:10] + 4
#' r <- call_reactivity(Y, controls = 31:60)
#' sets <- list(hit = paste0("ag", 1:10), null = paste0("ag", 11:20))
#' offset_check(r, sets, group = rep(c(1, 0), each = 30))
#'
#' @seealso [burden_test()]
#' @export
offset_check <- function(object, sets, group, covariates = NULL,
                         symbols = NULL, min_present = 10L) {
    Z <- resolve_calls(object, "count")$calls
    n <- nrow(Z)
    symbols <- resolve_symbols(symbols, Z)
    y <- resolve_group(group, n)
    min_present <- as.integer(min_present)
    if (is.na(min_present) || min_present < 1L)
        stop("`min_present` must be >= 1.")
    if (!is.list(sets) || !length(sets)) stop("`sets` must be a non-empty list.")
    if (is.null(names(sets)) || anyDuplicated(names(sets)))
        stop("`sets` must have unique names.")

    cov_df <- burden_covariates(covariates, n)
    logt <- log(rowSums(Z) + 1)
    g <- factor(y, levels = c(0L, 1L))

    rows <- lapply(names(sets), function(nm) {
        idx <- which(symbols %in% sets[[nm]])
        if (length(idx) < min_present) return(NULL)
        cnt <- rowSums(Z[, idx, drop = FALSE])
        if (sum(cnt) == 0) return(NULL)
        fixed <- nb_one(cnt, g, cov_df, logt)
        free <- nb_free(cnt, g, cov_df, logt)
        if (is.null(fixed) || is.null(free)) return(NULL)
        data.frame(set = nm, b_logT = free$b, se_logT = free$se,
                   p_unit = free$p_unit, rr_fixed = fixed$rr,
                   p_fixed = fixed$p_lrt, rr_free = free$rr,
                   p_free = free$p_lrt, stringsAsFactors = FALSE)
    })
    res <- do.call(rbind, rows)
    if (is.null(res))
        stop("no set could be fitted both ways.")
    res$p_unit_bh <- stats::p.adjust(res$p_unit, "BH")
    rownames(res) <- NULL
    structure(res, n_sets = length(sets),
              class = c("antibodyome_offset_check", "data.frame"))
}

#' @export
print.antibodyome_offset_check <- function(x, ...) {
    q <- stats::quantile(x$b_logT, c(0.25, 0.5, 0.75), na.rm = TRUE)
    cat(sprintf("<antibodyome offset check> %d of %d sets fitted both ways\n",
                nrow(x), attr(x, "n_sets")))
    cat(sprintf("  coefficient on log(T + 1): median %.3f, IQR %.3f-%.3f\n",
                q[2], q[1], q[3]))
    cat(sprintf("  %.1f%% below 1; %.1f%% differ from 1 at BH < 0.05\n",
                100 * mean(x$b_logT < 1, na.rm = TRUE),
                100 * mean(x$p_unit_bh < 0.05, na.rm = TRUE)))
    cat(sprintf("  the offset asserts 1; %s\n",
                if (abs(q[2] - 1) <= 0.1)
                    "that is close to what these data chose" else
                    "these data would have chosen otherwise, read depletions with care"))
    invisible(x)
}


# The same model with log(T + 1) free rather than fixed, used only by
# offset_check(). The Wald test is against one, not against zero: whether the
# count matters is not in question, only whether it scales.
nb_free <- function(cnt, g, cov_df, logt) {
    d <- data.frame(n = cnt, g = g, .lt = logt)
    if (!is.null(cov_df) && ncol(cov_df) > 0) d <- cbind(d, cov_df)
    cv <- setdiff(names(d), c("n", "g"))
    fit <- function(rhs) tryCatch(
        suppressWarnings(MASS::glm.nb(stats::as.formula(paste("n ~", rhs)),
                                      data = d)),
        error = function(e) NULL)
    m1 <- fit(paste(c("g", cv), collapse = " + "))
    m0 <- fit(paste(cv, collapse = " + "))
    if (is.null(m1) || is.null(m0)) return(NULL)
    cf <- stats::coef(summary(m1))
    rg <- grep("^g", rownames(cf))
    if (!length(rg) || !(".lt" %in% rownames(cf))) return(NULL)
    b <- cf[".lt", 1]
    se <- cf[".lt", 2]
    lrt <- 2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(m0)))
    list(rr = exp(cf[rg[1], 1]), b = b, se = se,
         p_lrt = stats::pchisq(max(lrt, 0), df = 1, lower.tail = FALSE),
         p_unit = 2 * stats::pnorm(abs((b - 1) / se), lower.tail = FALSE))
}


# One set: the full model against the same model without the group. Both are
# allowed to fail, because a count that is zero in most sera and clustered in
# a few will sometimes defeat the dispersion estimate, and a set that cannot
# be fitted is better absent than reported with a fabricated number.
nb_one <- function(cnt, g, cov_df, off) {
    d <- data.frame(n = cnt, g = g)
    if (!is.null(cov_df) && ncol(cov_df) > 0) d <- cbind(d, cov_df)
    d$.off <- off
    cv <- setdiff(names(d), c("n", "g", ".off"))
    rhs1 <- paste(c("g", cv), collapse = " + ")
    rhs0 <- if (length(cv)) paste(cv, collapse = " + ") else "1"
    fit <- function(rhs) tryCatch(
        suppressWarnings(MASS::glm.nb(
            stats::as.formula(sprintf("n ~ %s + offset(.off)", rhs)), data = d)),
        error = function(e) NULL)
    m1 <- fit(rhs1)
    m0 <- fit(rhs0)
    if (is.null(m1) || is.null(m0)) return(NULL)
    cf <- stats::coef(summary(m1))
    row <- grep("^g", rownames(cf))
    if (!length(row)) return(NULL)
    b <- cf[row[1], 1]
    se <- cf[row[1], 2]
    lrt <- 2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(m0)))
    list(rr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p_lrt = stats::pchisq(max(lrt, 0), df = 1, lower.tail = FALSE))
}

# Covariates go into the model frame as they are, unlike kernel_test() which
# needs them as a numeric projection. The reserved names are checked because
# a column called "g" would silently become the group.
burden_covariates <- function(covariates, n) {
    if (is.null(covariates)) return(NULL)
    d <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(d) != n)
        stop("`covariates` has ", nrow(d), " rows, need ", n, ".")
    if (anyNA(d)) stop("`covariates` has missing values.")
    bad <- intersect(names(d), c("n", "g", ".off", ".am"))
    if (length(bad))
        stop("`covariates` must not use the reserved name(s) ",
             paste(bad, collapse = ", "), "; rename the column(s).")
    d[] <- lapply(d, function(v) if (is.character(v)) factor(v) else v)
    d <- d[, vapply(d, function(v) length(unique(v)) > 1L, logical(1)),
           drop = FALSE]
    if (!ncol(d)) return(NULL)
    d
}
