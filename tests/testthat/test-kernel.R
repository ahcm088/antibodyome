# --------------------------------------------------------------------------
# kernel_test()
# --------------------------------------------------------------------------
# Three things are worth testing here beyond the usual argument handling.
# That the test is exact, which shows up as a rejection rate at the nominal
# level under a true null and as p = 1 when the strata leave nothing to
# permute. That burden and SKAT behave the way the choice between them
# assumes: burden when the antigens of a set move together, SKAT when they
# move in opposite directions. And that a rerun reproduces, because the
# thesis results depend on the per-set seeding.
# --------------------------------------------------------------------------

calls_matrix <- function(n = 60, p = 40, rate = 0.15, seed = 1) {
    set.seed(seed)
    matrix(stats::rbinom(n * p, 1, rate), n, p,
           dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
}

two_sets <- list(target = paste0("ag", 1:10), other = paste0("ag", 11:20))


# --- it runs, and says what it ran ----------------------------------------

test_that("a plain call returns one row per testable set", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    res <- kernel_test(Z, two_sets, y, stages = 199, seed = 7)

    expect_s3_class(res, "antibodyome_kernel")
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 2L)
    expect_setequal(res$set, c("target", "other"))
    expect_true(all(c("q_skat", "q_burden", "p_skat", "p_burden", "B",
                      "p_skat_bh", "p_burden_bh") %in% names(res)))
    expect_equal(res$n_antigens, c(10L, 10L))
    expect_true(all(res$direction %in% c("enriched", "depleted")))
    expect_equal(attr(res, "nuisance"), "count")
    expect_equal(attr(res, "n_sets"), 2L)
})

test_that("p-values respect the permutation floor and the unit interval", {
    Z <- calls_matrix()
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30), stages = 99,
                       seed = 3)
    expect_true(all(res$p_skat >= 1 / 100, res$p_burden >= 1 / 100))
    expect_true(all(res$p_skat <= 1, res$p_burden <= 1))
    expect_true(all(res$B == 99))
})

test_that("the result is ordered by the smaller of the two p-values", {
    Z <- calls_matrix(p = 60)
    Z[1:30, 1:10] <- stats::rbinom(300, 1, 0.55)
    sets <- list(a = paste0("ag", 1:10), b = paste0("ag", 11:20),
                 c = paste0("ag", 21:30))
    res <- kernel_test(Z, sets, rep(c(1, 0), each = 30), stages = 199,
                       seed = 11)
    expect_false(is.unsorted(pmin(res$p_skat, res$p_burden)))
    expect_equal(res$set[1], "a")
})

test_that("term annotation is carried through when the sets have it", {
    Z <- calls_matrix()
    sets <- structure(two_sets, class = c("antibodyome_sets", "list"),
                      terms = data.frame(
                          GOID = c("target", "other"),
                          TERM = c("a specific thing", "a generic thing"),
                          ONTOLOGY = c("MF", "BP"),
                          stringsAsFactors = FALSE))
    res <- kernel_test(Z, sets, rep(c(1, 0), each = 30), stages = 99, seed = 2)
    expect_true("term" %in% names(res))
    expect_equal(res$term[match("target", res$set)], "a specific thing")
})


# --- exactness ------------------------------------------------------------

test_that("strata that pin the outcome leave nothing to permute", {
    # when each stratum is wholly one group, every permutation returns the
    # same outcome, so the statistic is never exceeded and p must be 1.
    #
    # This is the test that catches a lost tie. It bites only where the BLAS
    # returns different last bits for the one-column and the k-column solve,
    # which happened on Linux and not on Windows or macOS, so a green run
    # here does not mean the tolerance in `kernel_one()` is unnecessary.
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    res <- kernel_test(Z, two_sets, y, strata = factor(y), stages = 99,
                       seed = 5)
    expect_equal(res$p_skat, c(1, 1))
    expect_equal(res$p_burden, c(1, 1))
})

test_that("the rejection rate under a true null is near the nominal level", {
    skip_on_cran()
    # 300 replications of a single set at B = 99; an exact test cannot
    # reject more often than nominal, so the check is one-sided in spirit
    reject <- vapply(seq_len(300), function(i) {
        Z <- calls_matrix(n = 40, p = 20, seed = 1000 + i)
        y <- rep(c(1, 0), each = 20)
        r <- kernel_test(Z, two_sets["target"], y, stages = 99, seed = i,
                         min_present = 5)
        c(r$p_burden[1], r$p_skat[1])
    }, numeric(2))
    expect_lt(mean(reject[1, ] <= 0.05), 0.12)
    expect_lt(mean(reject[2, ] <= 0.05), 0.12)
    expect_gt(mean(reject[1, ] <= 0.5), 0.3)
})

test_that("a planted signal is found and a null set is not", {
    Z <- calls_matrix(p = 40)
    Z[1:30, 1:10] <- stats::rbinom(300, 1, 0.6)
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30), stages = 999,
                       seed = 13)
    hit <- res[res$set == "target", ]
    nul <- res[res$set == "other", ]
    expect_lt(hit$p_burden, 0.005)
    expect_lt(hit$p_skat, 0.005)
    expect_equal(hit$direction, "enriched")
    expect_gt(min(nul$p_burden, nul$p_skat), 0.01)
})

test_that("a depleted set is reported as depleted", {
    Z <- calls_matrix(p = 40, rate = 0.4)
    Z[1:30, 1:10] <- stats::rbinom(300, 1, 0.05)
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30), stages = 199,
                       seed = 17)
    expect_equal(res$direction[res$set == "target"], "depleted")
})


# --- burden against SKAT --------------------------------------------------

test_that("burden wins when the set moves one way, SKAT when it splits", {
    # the effects are kept modest on purpose: a strong signal puts both
    # p-values on the permutation floor and the comparison says nothing
    n <- 80
    y <- rep(c(1, 0), each = n / 2)

    one_way <- calls_matrix(n = n, p = 40, seed = 21)
    one_way[1:40, 1:10] <- stats::rbinom(400, 1, 0.20)

    split <- calls_matrix(n = n, p = 40, rate = 0.25, seed = 21)
    split[1:40, 1:5] <- stats::rbinom(200, 1, 0.40)
    split[1:40, 6:10] <- stats::rbinom(200, 1, 0.10)

    a <- kernel_test(one_way, two_sets["target"], y, stages = 4999, seed = 31)
    b <- kernel_test(split, two_sets["target"], y, stages = 4999, seed = 31)

    expect_lt(a$p_burden, a$p_skat)
    expect_lt(b$p_skat, b$p_burden)
    # the split set cancels in the burden statistic, which is the whole
    # reason both are reported
    expect_gt(b$p_burden, 0.05)
})

test_that("the two statistics are reported separately and never merged", {
    expect_false(any(grepl("combin|fisher|omnibus|rho",
                           names(formals(kernel_test)))))
    Z <- calls_matrix()
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30), stages = 99,
                       seed = 2)
    expect_false(any(grepl("^p$|combined|omnibus", names(res))))
})


# --- reproducibility and parallelism --------------------------------------

test_that("the same seed reproduces and a different seed does not", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    a <- kernel_test(Z, two_sets, y, stages = 199, seed = 42)
    b <- kernel_test(Z, two_sets, y, stages = 199, seed = 42)
    c3 <- kernel_test(Z, two_sets, y, stages = 199, seed = 43)
    expect_identical(a$p_burden, b$p_burden)
    expect_identical(a$p_skat, b$p_skat)
    expect_false(isTRUE(all.equal(a$p_skat, c3$p_skat)) &&
                     isTRUE(all.equal(a$p_burden, c3$p_burden)))
})

test_that("the statistic does not depend on how many cores ran it", {
    skip_on_cran()
    Z <- calls_matrix(p = 60)
    Z[1:30, 1:10] <- stats::rbinom(300, 1, 0.5)
    sets <- list(a = paste0("ag", 1:10), b = paste0("ag", 11:20),
                 c = paste0("ag", 21:30), d = paste0("ag", 31:40))
    y <- rep(c(1, 0), each = 30)
    one <- kernel_test(Z, sets, y, stages = 199, seed = 8, cores = 1)
    two <- kernel_test(Z, sets, y, stages = 199, seed = 8, cores = 2)
    expect_identical(as.data.frame(one), as.data.frame(two))
})

test_that("permutation budgets are spent in stages", {
    Z <- calls_matrix(p = 40)
    Z[1:30, 1:10] <- stats::rbinom(300, 1, 0.6)
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30),
                       stages = c(199, 1999), seed = 19)
    expect_equal(res$B[res$set == "target"], 1999)
    expect_equal(res$B[res$set == "other"], 199)
})

test_that("a screen of 1 promotes everything", {
    Z <- calls_matrix()
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30),
                       stages = c(99, 199), screen = 1, seed = 23)
    expect_true(all(res$B == 199))
})


# --- the nuisance ---------------------------------------------------------

test_that("the level nuisance warns and needs the z-scores", {
    set.seed(4)
    Y <- matrix(stats::rnorm(60 * 40), 60, 40,
                dimnames = list(NULL, paste0("ag", 1:40)))
    Y[1:30, 1:8] <- Y[1:30, 1:8] + 4
    r <- call_reactivity(Y, controls = 31:60)
    y <- rep(c(1, 0), each = 30)

    expect_warning(kernel_test(r, two_sets, y, nuisance = "level",
                               stages = 99, seed = 1),
                   "global level")
    expect_error(suppressWarnings(
        kernel_test(r$calls, two_sets, y, nuisance = "level", stages = 99,
                    seed = 1)),
        "needs the z-scores")
})

test_that("the count nuisance is what the set does not contain", {
    # a set holding every antigen on the array leaves a constant nuisance,
    # which the design matrix absorbs into the intercept rather than failing
    Z <- calls_matrix(p = 12)
    all_of_it <- list(everything = colnames(Z))
    res <- kernel_test(Z, all_of_it, rep(c(1, 0), each = 30), stages = 99,
                       seed = 1)
    expect_equal(nrow(res), 1L)
    expect_true(is.finite(res$q_burden))
})

test_that("a reactivity object and its calls matrix agree", {
    set.seed(6)
    Y <- matrix(stats::rnorm(60 * 40), 60, 40,
                dimnames = list(NULL, paste0("ag", 1:40)))
    Y[1:30, 1:8] <- Y[1:30, 1:8] + 3
    r <- call_reactivity(Y, controls = 31:60)
    y <- rep(c(1, 0), each = 30)
    a <- kernel_test(r, two_sets, y, stages = 199, seed = 9)
    b <- kernel_test(r$calls, two_sets, y, stages = 199, seed = 9)
    expect_identical(as.data.frame(a), as.data.frame(b))
})


# --- covariates, strata, weights ------------------------------------------

test_that("covariates are turned into a model matrix and constants dropped", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    cv <- data.frame(site = rep(c("a", "b"), 30),
                     always = rep("x", 60),
                     age = seq_len(60), stringsAsFactors = FALSE)
    res <- kernel_test(Z, two_sets, y, covariates = cv, stages = 99, seed = 1)
    expect_equal(nrow(res), 2L)

    m <- covariate_matrix(cv, 60)
    expect_equal(ncol(m), 2L)
    expect_false("always" %in% colnames(m))
    expect_null(covariate_matrix(data.frame(k = rep(1, 60)), 60))
    expect_null(covariate_matrix(NULL, 60))
})

test_that("strata are checked before anything is permuted", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    expect_error(kernel_test(Z, two_sets, y, strata = factor(seq_len(60)),
                             stages = 99),
                 "nothing to permute")
    expect_error(kernel_test(Z, two_sets, y, strata = factor(1:10)), "length")
    expect_warning(kernel_test(Z, two_sets, y,
                               strata = factor(c(rep("a", 59), "b")),
                               stages = 99, seed = 1),
                   "single sample")
})

test_that("weights are validated and change the statistic", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    expect_error(kernel_test(Z, two_sets, y, weights = 1:3), "length ncol")
    expect_error(kernel_test(Z, two_sets, y, weights = rep(0, 40)),
                 "all zero")
    expect_error(kernel_test(Z, two_sets, y, weights = c(NA, rep(1, 39))),
                 "finite")

    w <- rep(1, 40)
    w[1:5] <- 0                        # weighting half the target set out
    a <- kernel_test(Z, two_sets, y, stages = 99, seed = 1)
    b <- kernel_test(Z, two_sets, y, weights = w, stages = 99, seed = 1)
    expect_false(isTRUE(all.equal(a$q_burden, b$q_burden)))
})


# --- argument handling ----------------------------------------------------

test_that("the outcome is checked", {
    Z <- calls_matrix()
    expect_error(kernel_test(Z, two_sets, rep(1, 10)), "length 10")
    expect_error(kernel_test(Z, two_sets, c(NA, rep(1, 59))), "missing")
    expect_error(kernel_test(Z, two_sets, rep(c(1, 2), 30)), "0/1")
    expect_error(kernel_test(Z, two_sets, rep(1, 60)), "only one value")
    expect_error(kernel_test(Z, two_sets, factor(rep(c("a", "b", "c"), 20))),
                 "two groups")

    y <- rep(c(1, 0), each = 30)
    f <- factor(rep(c("case", "control"), each = 30),
                levels = c("control", "case"))
    a <- kernel_test(Z, two_sets, y, stages = 99, seed = 1)
    b <- kernel_test(Z, two_sets, f, stages = 99, seed = 1)
    expect_identical(a$q_burden, b$q_burden)
    expect_identical(as.integer(rep(c(TRUE, FALSE), each = 30)),
                     resolve_group(rep(c(TRUE, FALSE), each = 30), 60))
})

test_that("sets and symbols are checked", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    expect_error(kernel_test(Z, list(), y), "non-empty")
    expect_error(kernel_test(Z, unname(two_sets), y), "unique names")
    expect_error(kernel_test(Z, list(x = c("nope", "nada")), y),
                 "no set has 10 antigens")
    expect_error(kernel_test(Z, two_sets, y, symbols = letters), "length ncol")

    dimnames(Z) <- NULL
    expect_error(kernel_test(Z, two_sets, y), "no `symbols` and no column")
})

test_that("the resampling plan is checked", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 30)
    expect_error(kernel_test(Z, two_sets, y, stages = c(999, 99)),
                 "increasing")
    expect_error(kernel_test(Z, two_sets, y, stages = 0), "increasing")
    expect_error(kernel_test(Z, two_sets, y, stages = 99, screen = 0),
                 "`screen`")
    expect_error(kernel_test(Z, two_sets, y, stages = 99, min_present = 0),
                 "min_present")
})

test_that("a matrix that is not 0/1 is refused", {
    Y <- matrix(stats::rnorm(600), 60, 10,
                dimnames = list(NULL, paste0("ag", 1:10)))
    expect_error(kernel_test(Y, two_sets, rep(c(1, 0), each = 30)),
                 "0/1 matrix of calls")
})


# --- printing -------------------------------------------------------------

test_that("the print method reports the configuration", {
    Z <- calls_matrix()
    res <- kernel_test(Z, two_sets, rep(c(1, 0), each = 30), stages = 99,
                       seed = 1)
    out <- utils::capture.output(print(res))
    expect_true(any(grepl("2 of 2 sets tested on 60 sera", out)))
    expect_true(any(grepl("nuisance: count", out)))
    expect_true(any(grepl("BH < 0.05", out)))
})
