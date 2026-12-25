# Historical A12 score test. Retained for numerical reproduction.
# See blocked_test() for the fixed-budget, label-blind implementation.

#' Kernel and Burden Score Tests for Antigen Sets
#'
#' Tests each antigen set for association with an outcome, by permutation,
#' reporting a burden statistic and a SKAT statistic side by side.
#'
#' @param object An `antibodyome_reactivity` object from [call_reactivity()],
#'   or a 0/1 matrix of reactivity calls, samples x antigens.
#' @param sets A named list of character vectors of antigen symbols, such as
#'   [disjoint_partition()] returns. See Details on why a partition.
#' @param group The outcome, length `nrow(object)`. A logical vector, a 0/1
#'   vector, or a two-level factor, in which case the second level is the
#'   group of interest. Missing values are not allowed; subset first.
#' @param covariates Optional data frame or matrix of covariates to project
#'   out of the outcome alongside the nuisance. Character columns are made
#'   factors and constant columns dropped.
#' @param strata Optional factor. The outcome is permuted only within its
#'   levels, so whatever defines the strata is held fixed under the null.
#'   Default `NULL` permutes freely.
#' @param symbols Character vector naming the antigen of each column, in
#'   column order. Default `NULL` uses the column names. Supply it when the
#'   columns are probes and the sets are genes.
#' @param nuisance `"count"` (default) projects out the number of
#'   reactivities the serum has *outside* the set under test. `"level"`
#'   projects out the serum's median z outside the set, which is the choice
#'   this package warns against; see Details.
#' @param weights Optional numeric vector of per-antigen weights, length
#'   `ncol(object)`. Default `NULL` weights every antigen equally. Weights
#'   must not be computed from `group`, directly or through a subset it
#'   defines; see Details.
#' @param stages Integer vector of permutation budgets, increasing. Every set
#'   is run at the first; a set is promoted to the next only if it is still
#'   interesting. Default `c(199, 4999, 99999)`.
#' @param screen Numeric. A set is promoted from the first stage to the
#'   second when the smaller of its two p-values is at most this. Default
#'   0.05. Later promotions need a p-value at the previous stage's resolution
#'   limit.
#' @param min_present Integer. Sets with fewer than this many antigens on the
#'   array are not tested. Default 10. Use 5 when testing a short list of
#'   sets already chosen elsewhere, such as a replication.
#' @param cores Integer. Sets are distributed over this many processes.
#'   Default 1. Results do not depend on it, because each set carries its own
#'   seed.
#' @param seed Integer. Set `i` of those tested is permuted from
#'   `seed + i`, so a rerun reproduces exactly.
#' @param verbose Logical. Report the size and timing of each stage.
#'
#' @details
#' ## Sets should be a partition
#'
#' Run over all Gene Ontology terms this test will return a long list of
#' significant sets that are largely the same antigens counted many times:
#' each antigen on a 1,534-antigen array sits in roughly 65 of the 2,576
#' usable terms. Benjamini-Hochberg does not repair that, because it controls
#' the false discovery rate over the family and says nothing about redundancy
#' within it. A [disjoint_partition()] removes shared antigens.
#' Statistical dependence may persist.
#'
#' ## The nuisance
#'
#' `nuisance = "count"` is the default on evidence, not taste. Sera differ in
#' how many antigens they react to, that count differs between cohorts, and
#' it survives the per-serum centring of [call_reactivity()]. In a contrast
#' of healthy against healthy, conditioning on the serum's global level left
#' 22% of sets significant after correction while conditioning on the count
#' left 0%. `"level"` is kept so that published analyses using it can be
#' reproduced, and warns.
#'
#' ## Limits of inference
#'
#' Historical A12 procedure. Estimates derived from the group labels,
#' including control-defined reactivity calls, are held fixed. Projection
#' of nuisance covariates does not ensure exchangeability of raw labels.
#' Adaptive stages and the union of two BH lists carry no joint error
#' guarantee here. Use [blocked_test()] for a fixed-budget analysis with
#' label-blind preprocessing. Check the assumptions of its blocks.
#'
#' P-values are `(count + 1) / (B + 1)`, counting the observed statistic as
#' one draw from its own permutation distribution. The smallest value a stage
#' can return is therefore `1 / (B + 1)`.
#'
#' @return A data frame of class `antibodyome_kernel`, one row per tested
#'   set, ordered by the smaller of the two p-values, with columns: `set`,
#'   `n_antigens` present on the array, `hits` total reactivity calls,
#'   `direction` (`"enriched"` or `"depleted"`, from the sign of the summed
#'   score), `q_skat`, `q_burden`, `p_skat`, `p_burden`, `B` the budget the
#'   set reached, and the Benjamini-Hochberg values `p_skat_bh` and
#'   `p_burden_bh`. A `term` column is added when `sets` carries annotation
#'   from [antigen_sets()].
#'
#' @examples
#' set.seed(1)
#' Y <- matrix(rnorm(60 * 60), 60, 60,
#'             dimnames = list(NULL, paste0("ag", 1:60)))
#' Y[1:30, 1:8] <- Y[1:30, 1:8] + 4
#' r <- call_reactivity(Y, controls = 31:60)
#' sets <- list(hit = paste0("ag", 1:10), null = paste0("ag", 11:20))
#' kernel_test(r, sets, group = rep(c(1, 0), each = 30),
#'             stages = 199, min_present = 5)
#'
#' @seealso [call_reactivity()], [disjoint_partition()]
#' @export
kernel_test <- function(object, sets, group, covariates = NULL, strata = NULL,
                        symbols = NULL, nuisance = c("count", "level"),
                        weights = NULL, stages = c(199L, 4999L, 99999L),
                        screen = 0.05, min_present = 10L, cores = 1L,
                        seed = 1L, verbose = FALSE) {
    nuisance <- match.arg(nuisance)
    if (nuisance == "level")
        warning("nuisance = \"level\" conditions on the serum's global level, ",
                "which per-serum centring has already removed. It leaves the ",
                "reactivity count unadjusted and inflates the number of ",
                "significant sets. Use \"count\" unless reproducing an older ",
                "analysis.", call. = FALSE)

    parts <- resolve_calls(object, nuisance)
    Z <- parts$calls
    zmat <- parts$z
    n <- nrow(Z)

    symbols <- resolve_symbols(symbols, Z)
    y <- resolve_group(group, n)
    Cmat <- covariate_matrix(covariates, n)
    strata_idx <- resolve_strata(strata, n)
    w <- resolve_weights(weights, ncol(Z))

    stages <- as.integer(stages)
    if (anyNA(stages) || any(stages < 1L) || is.unsorted(stages, strictly = TRUE))
        stop("`stages` must be increasing positive integers.")
    if (!is.numeric(screen) || length(screen) != 1L || is.na(screen) ||
        screen <= 0 || screen > 1)
        stop("`screen` must be a single number in (0, 1].")
    min_present <- as.integer(min_present)
    if (is.na(min_present) || min_present < 1L)
        stop("`min_present` must be >= 1.")
    cores <- max(1L, as.integer(cores))
    seed <- as.integer(seed)
    if (is.na(seed)) stop("`seed` must be a single integer.")

    if (!is.list(sets) || !length(sets)) stop("`sets` must be a non-empty list.")
    if (is.null(names(sets)) || anyDuplicated(names(sets)))
        stop("`sets` must have unique names.")
    use <- lapply(sets, function(s) which(symbols %in% s))
    keep <- lengths(use) >= min_present &
        vapply(use, function(i) sum(Z[, i, drop = FALSE]) > 0, logical(1))
    use <- use[keep]
    if (!length(use))
        stop("no set has ", min_present, " antigens on the array with at ",
             "least one reactivity call. Lower `min_present`, or check that ",
             "`symbols` and the set members use the same vocabulary.")

    Ttot <- rowSums(Z)
    args <- list(Z = Z, z = zmat, y = y, strata_idx = strata_idx, Cmat = Cmat,
                 w = w, Ttot = Ttot, nuisance = nuisance, chunk = 500L)

    # A worker process has no reason to have this package installed, so what
    # is sent to it must not reach back into the namespace: both the statistic
    # and the wrapper that calls it are re-parented onto the global
    # environment before they travel.
    cl <- NULL
    remote <- NULL
    if (cores > 1L) {
        cl <- parallel::makeCluster(cores)
        on.exit(parallel::stopCluster(cl), add = TRUE)
        worker <- kernel_one
        environment(worker) <- new.env(parent = globalenv())
        parallel::clusterExport(cl, ".ab_kernel_one",
                                envir = list2env(list(.ab_kernel_one = worker)))
        remote <- function(idx, seed, B, args)
            do.call(get(".ab_kernel_one", envir = globalenv()),
                    c(list(idx = idx, seed = seed, B = B), args))
        environment(remote) <- globalenv()
    }

    run <- function(sel, B) {
        seeds <- seed + match(sel, names(use))
        o <- if (is.null(cl))
            Map(function(idx, s) do.call(kernel_one,
                                         c(list(idx = idx, seed = s, B = B),
                                           args)),
                use[sel], seeds)
        else
            parallel::clusterMap(cl, remote, idx = use[sel], seed = seeds,
                                 MoreArgs = list(B = B, args = args),
                                 SIMPLIFY = FALSE)
        res <- do.call(rbind, o)
        res$set <- sel
        res
    }

    t0 <- Sys.time()
    res <- run(names(use), stages[1L])
    if (verbose)
        message(sprintf("stage 1: %d sets at B = %d (%.1f min)", nrow(res),
                        stages[1L],
                        as.numeric(difftime(Sys.time(), t0, units = "mins"))))

    for (k in seq_along(stages)[-1L]) {
        prev <- stages[k - 1L]
        cut <- if (k == 2L) screen else 2 / (prev + 1)
        sel <- res$set[res$B == prev & pmin(res$p_skat, res$p_burden) <= cut]
        if (!length(sel)) break
        r <- run(sel, stages[k])
        res[match(sel, res$set), names(r)] <- r
        if (verbose)
            message(sprintf("stage %d: %d sets at B = %d", k, length(sel),
                            stages[k]))
    }

    info <- attr(sets, "terms")
    if (!is.null(info) && all(c("GOID", "TERM") %in% names(info)))
        res$term <- info$TERM[match(res$set, info$GOID)]
    res$p_skat_bh <- stats::p.adjust(res$p_skat, "BH")
    res$p_burden_bh <- stats::p.adjust(res$p_burden, "BH")
    res <- res[order(pmin(res$p_skat, res$p_burden), -res$q_burden), ]
    first <- c("set", "n_antigens", "hits", "direction")
    res <- res[, c(first, setdiff(names(res), first)), drop = FALSE]
    rownames(res) <- NULL
    structure(res,
              nuisance = nuisance, stages = stages, n_tested = nrow(res),
              n_sets = length(sets), n_samples = n,
              class = c("antibodyome_kernel", "data.frame"))
}

#' @export
print.antibodyome_kernel <- function(x, n = 6L, ...) {
    cat(sprintf("<antibodyome kernel test> %d of %d sets tested on %d sera\n",
                nrow(x), attr(x, "n_sets"), attr(x, "n_samples")))
    cat(sprintf("  nuisance: %s%s\n", attr(x, "nuisance"),
                if (identical(attr(x, "nuisance"), "level"))
                    " (not recommended)" else ""))
    cat(sprintf("  permutations: %s\n",
                paste(attr(x, "stages"), collapse = " -> ")))
    cat(sprintf("  BH < 0.05: burden %d, SKAT %d, either %d\n",
                sum(x$p_burden_bh < 0.05), sum(x$p_skat_bh < 0.05),
                sum(pmin(x$p_burden_bh, x$p_skat_bh) < 0.05)))
    show <- c("set", "n_antigens", "direction", "p_burden", "p_skat")
    print(utils::head(as.data.frame(x)[, show, drop = FALSE], n))
    if (nrow(x) > n) cat(sprintf("  ... %d more\n", nrow(x) - n))
    invisible(x)
}


# --- the statistic, for one set -------------------------------------------
# Deliberately self-contained: it calls nothing from this package, so a copy
# of it can be handed to a worker process that has never heard of the
# package. `strata_idx` is a list of row indices, in the order the strata
# were given, because the permutation stream depends on that order.
kernel_one <- function(idx, seed, Z, z, y, strata_idx, Cmat, w, B, Ttot,
                       nuisance, chunk = 500L) {
    n <- length(y)
    g <- if (nuisance == "count") Ttot - rowSums(Z[, idx, drop = FALSE])
         else apply(z[, -idx, drop = FALSE], 1, stats::median, na.rm = TRUE)
    qrH <- qr(cbind(1, Cmat, g))
    A <- sweep(Z[, idx, drop = FALSE], 2, w[idx], "*")

    ytil <- qr.resid(qrH, matrix(as.numeric(y), n, 1))
    v0 <- as.numeric(crossprod(A, ytil))
    Qs0 <- sum(v0^2)
    Qb0 <- sum(v0)^2

    set.seed(seed)
    cs <- 0L; cb <- 0L; done <- 0L
    while (done < B) {
        k <- min(chunk, B - done)
        Yp <- vapply(seq_len(k), function(b) {
            out <- y
            for (i in strata_idx) if (length(i) > 1L) out[i] <- y[sample(i)]
            as.numeric(out)
        }, numeric(n))
        Yp <- qr.resid(qrH, Yp)
        V <- crossprod(A, Yp)
        # Ties must count toward the p-value or the test is anticonservative.
        # The observed statistic comes from a one-column solve and the
        # permuted ones from a k-column solve, so a mathematically exact tie
        # can differ in the last bits once the BLAS dispatches by shape. Do
        # not drop the tolerance: without it a design whose strata pin the
        # outcome returns the smallest attainable p-value instead of 1, which
        # is what `blocked_one()` guards against for the same reason.
        cs <- cs + sum(colSums(V^2) >= Qs0 - 1e-10 * max(1, Qs0))
        cb <- cb + sum(colSums(V)^2 >= Qb0 - 1e-10 * max(1, Qb0))
        done <- done + k
    }
    data.frame(n_antigens = length(idx),
               hits = sum(Z[, idx, drop = FALSE] > 0),
               direction = if (sum(v0) >= 0) "enriched" else "depleted",
               q_skat = Qs0, q_burden = Qb0,
               p_skat = (cs + 1) / (B + 1),
               p_burden = (cb + 1) / (B + 1),
               B = B, stringsAsFactors = FALSE)
}


# --- argument handling ----------------------------------------------------

resolve_calls <- function(object, nuisance) {
    if (inherits(object, "antibodyome_reactivity")) {
        if (identical(nuisance, "level") && !isTRUE(object$centered))
            warning("the calls were made without per-serum centring, so the ",
                    "global level is already in them.", call. = FALSE)
        return(list(calls = object$calls, z = object$z))
    }
    M <- as.matrix(object)
    if (!is.numeric(M)) stop("`object` must be numeric or a reactivity object.")
    if (!all(M %in% c(0, 1)))
        stop("`object` must be a 0/1 matrix of calls, or an ",
             "`antibodyome_reactivity` object.")
    if (identical(nuisance, "level"))
        stop("nuisance = \"level\" needs the z-scores; pass the object from ",
             "call_reactivity() rather than the calls matrix.")
    list(calls = M, z = NULL)
}

resolve_symbols <- function(symbols, Z) {
    if (is.null(symbols)) {
        if (is.null(colnames(Z)))
            stop("no `symbols` and no column names; one of the two must name ",
                 "the antigens.")
        return(colnames(Z))
    }
    if (!is.character(symbols) || length(symbols) != ncol(Z))
        stop("`symbols` must be a character vector of length ncol = ", ncol(Z))
    symbols
}

# A two-level factor becomes 0/1 with the SECOND level as the group of
# interest, so that relevel() controls the direction in the usual way.
resolve_group <- function(group, n) {
    if (length(group) != n)
        stop("`group` has length ", length(group), ", need ", n, ".")
    if (anyNA(group))
        stop("`group` has missing values; subset the samples before testing.")
    if (is.logical(group)) return(as.integer(group))
    if (is.character(group)) group <- factor(group)
    if (is.factor(group)) {
        if (nlevels(group) != 2L)
            stop("`group` is a factor with ", nlevels(group),
                 " levels; this test compares two groups.")
        return(as.integer(group == levels(group)[2L]))
    }
    if (is.numeric(group)) {
        u <- unique(group)
        if (!all(u %in% c(0, 1)))
            stop("numeric `group` must be 0/1; got ",
                 paste(utils::head(sort(u), 4), collapse = ", "))
        if (length(u) < 2L) stop("`group` has only one value.")
        return(as.integer(group))
    }
    stop("`group` must be logical, 0/1, or a two-level factor.")
}

covariate_matrix <- function(covariates, n) {
    if (is.null(covariates)) return(NULL)
    d <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(d) != n)
        stop("`covariates` has ", nrow(d), " rows, need ", n, ".")
    if (anyNA(d)) stop("`covariates` has missing values.")
    d[] <- lapply(d, function(v) if (is.character(v)) factor(v) else v)
    d <- d[, vapply(d, function(v) length(unique(v)) > 1L, logical(1)),
           drop = FALSE]
    if (!ncol(d)) return(NULL)
    stats::model.matrix(~ ., data = d)[, -1L, drop = FALSE]
}

resolve_strata <- function(strata, n) {
    if (is.null(strata)) return(list(seq_len(n)))
    if (length(strata) != n)
        stop("`strata` has length ", length(strata), ", need ", n, ".")
    if (anyNA(strata)) stop("`strata` has missing values.")
    f <- if (is.factor(strata)) strata else factor(strata)
    f <- droplevels(f)
    i <- lapply(levels(f), function(s) which(f == s))
    if (all(lengths(i) < 2L))
        stop("every stratum holds one sample, so there is nothing to permute.")
    if (any(lengths(i) < 2L))
        warning(sum(lengths(i) < 2L), " of ", length(i), " strata hold a ",
                "single sample; those samples are fixed under the null and ",
                "contribute nothing.", call. = FALSE)
    i
}

resolve_weights <- function(weights, p) {
    if (is.null(weights)) return(rep(1, p))
    if (!is.numeric(weights) || length(weights) != p)
        stop("`weights` must be a numeric vector of length ncol = ", p)
    if (anyNA(weights) || any(!is.finite(weights)))
        stop("`weights` must be finite.")
    if (all(weights == 0)) stop("`weights` are all zero.")
    weights
}
