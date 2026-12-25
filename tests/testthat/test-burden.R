# --------------------------------------------------------------------------
# burden_test()
# --------------------------------------------------------------------------
# What has to hold here is mostly about the rate: that the offset makes the
# coefficient a ratio of shares and not of counts, which is the whole reason
# the offset is there, and that a set where one group never reacts is
# flagged rather than reported as a finding with an interval.
# --------------------------------------------------------------------------

calls_matrix <- function(n = 80, p = 60, rate = 0.15, seed = 1) {
    set.seed(seed)
    matrix(stats::rbinom(n * p, 1, rate), n, p,
           dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
}

two_sets <- list(target = paste0("ag", 1:10), other = paste0("ag", 11:20))


test_that("a plain call returns a rate ratio per set", {
    Z <- calls_matrix()
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))

    expect_s3_class(res, "antibodyome_burden")
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 2L)
    expect_setequal(res$set, c("target", "other"))
    expect_true(all(c("rr", "lo", "hi", "p_lrt", "p_bh", "separation",
                      "hits_ref", "hits_alt", "total_hits") %in% names(res)))
    expect_true(all(res$lo < res$rr & res$rr < res$hi))
    expect_true(all(res$rr > 0))
    expect_equal(res$total_hits, res$hits_ref + res$hits_alt)
    expect_false(is.unsorted(res$p_lrt))
})

test_that("the rate ratio is a ratio of shares, not of counts", {
    # both groups put the same share of their reactivity in the set, but one
    # group reacts to twice as much overall; the offset has to see through it
    set.seed(3)
    p <- 60
    Z <- matrix(0L, 80, p,
                dimnames = list(NULL, paste0("ag", seq_len(p))))
    for (i in 1:40) Z[i, sample(p, 20)] <- 1L      # broad sera
    for (i in 41:80) Z[i, sample(p, 10)] <- 1L     # narrow sera
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    hit <- res[res$set == "target", ]

    expect_lt(abs(log(hit$rr)), log(1.5))
    expect_gt(hit$p_lrt, 0.05)

    # without the offset the same data look like a doubling
    raw <- burden_test(Z, two_sets, rep(c(1, 0), each = 40), relative = FALSE)
    expect_equal(attr(raw, "relative"), FALSE)
})

test_that("an enriched set is found", {
    Z <- calls_matrix()
    Z[1:40, 1:10] <- stats::rbinom(400, 1, 0.6)
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    hit <- res[res$set == "target", ]

    expect_gt(hit$rr, 1.5)
    expect_gt(hit$lo, 1)
    expect_lt(hit$p_lrt, 1e-4)
})

test_that("a share is compositional, and the kernel's nuisance is not", {
    # an enrichment in one set inflates the denominator of every other set,
    # so an untouched set reads as depleted. The raw counts say otherwise
    # (65 against 60 here) and so does kernel_test(), whose nuisance is the
    # count OUTSIDE the set and therefore absorbs the enrichment.
    Z <- calls_matrix()
    Z[1:40, 1:10] <- stats::rbinom(400, 1, 0.6)
    y <- rep(c(1, 0), each = 40)

    b <- burden_test(Z, two_sets, y)
    untouched <- b[b$set == "other", ]
    expect_lt(untouched$rr, 1)
    expect_lt(untouched$p_lrt, 0.05)
    expect_equal(untouched$hits_ref, 65)
    expect_equal(untouched$hits_alt, 60)

    k <- kernel_test(Z, two_sets, y, stages = c(199, 4999), seed = 5)
    expect_gt(min(k$p_burden[k$set == "other"], k$p_skat[k$set == "other"]),
              0.05)
})

test_that("a depleted set gives a rate ratio below one", {
    Z <- calls_matrix(rate = 0.4)
    Z[1:40, 1:10] <- 0L
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    hit <- res[res$set == "target", ]
    expect_lt(hit$rr, 1)
    expect_true(hit$separation)
    expect_equal(hit$hits_alt, 0)
})

test_that("separation is flagged rather than hidden", {
    Z <- calls_matrix(rate = 0.3)
    Z[41:80, 1:10] <- 0L                 # the reference group never reacts
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    expect_true(res$separation[res$set == "target"])
    expect_false(res$separation[res$set == "other"])
    out <- paste(utils::capture.output(print(res)), collapse = " ")
    expect_match(out, "1 separated")
})

test_that("the group of interest is the second level of a factor", {
    Z <- calls_matrix()
    Z[1:40, 1:10] <- stats::rbinom(400, 1, 0.6)
    f <- factor(rep(c("case", "control"), each = 40),
                levels = c("control", "case"))
    a <- burden_test(Z, two_sets, f)
    b <- burden_test(Z, two_sets, stats::relevel(f, "case"))

    expect_gt(a$rr[a$set == "target"], 1)
    expect_lt(b$rr[b$set == "target"], 1)
    expect_equal(a$rr[a$set == "target"], 1 / b$rr[b$set == "target"],
                 tolerance = 1e-5)
    expect_equal(a$p_lrt, b$p_lrt, tolerance = 1e-8)
})

test_that("covariates are adjusted for and reserved names refused", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 40)
    cv <- data.frame(site = rep(c("a", "b"), 40),
                     always = rep("x", 80), stringsAsFactors = FALSE)
    res <- burden_test(Z, two_sets, y, covariates = cv)
    expect_equal(nrow(res), 2L)

    d <- burden_covariates(cv, 80)
    expect_equal(names(d), "site")
    expect_s3_class(d$site, "factor")
    expect_null(burden_covariates(NULL, 80))
    expect_null(burden_covariates(data.frame(k = rep(1, 80)), 80))
    expect_error(burden_covariates(data.frame(g = seq_len(80)), 80),
                 "reserved name")
    expect_error(burden_test(Z, two_sets, y,
                             covariates = data.frame(n = seq_len(80))),
                 "reserved name")
    expect_error(burden_test(Z, two_sets, y,
                             covariates = data.frame(x = seq_len(10))),
                 "need 80")
})

test_that("sets below the size floor and empty sets are skipped", {
    Z <- calls_matrix()
    sets <- list(small = paste0("ag", 1:4), ok = paste0("ag", 11:25))
    res <- burden_test(Z, sets, rep(c(1, 0), each = 40))
    expect_equal(res$set, "ok")
    expect_equal(attr(res, "n_sets"), 2L)

    Z[, 1:10] <- 0L
    expect_error(burden_test(Z, two_sets["target"], rep(c(1, 0), each = 40)),
                 "no set could be fitted")
})

test_that("term annotation is carried through", {
    Z <- calls_matrix()
    sets <- structure(two_sets, class = c("antibodyome_sets", "list"),
                      terms = data.frame(GOID = c("target", "other"),
                                         TERM = c("thing one", "thing two"),
                                         stringsAsFactors = FALSE))
    res <- burden_test(Z, sets, rep(c(1, 0), each = 40))
    expect_equal(res$term[match("target", res$set)], "thing one")
})

test_that("the arguments are checked", {
    Z <- calls_matrix()
    y <- rep(c(1, 0), each = 40)
    expect_error(burden_test(Z, two_sets, rep(1, 10)), "length 10")
    expect_error(burden_test(Z, two_sets, c(NA, rep(1, 79))), "missing")
    expect_error(burden_test(Z, two_sets, factor(rep(c("a", "b", "c"), length.out = 80))),
                 "two groups")
    expect_error(burden_test(Z, list(), y), "non-empty")
    expect_error(burden_test(Z, unname(two_sets), y), "unique names")
    expect_error(burden_test(Z, two_sets, y, symbols = letters), "length ncol")
    expect_error(burden_test(Z, two_sets, y, relative = NA), "TRUE or FALSE")
    expect_error(burden_test(Z, two_sets, y, min_present = 0), "min_present")
    expect_error(burden_test(matrix(stats::rnorm(800), 80, 10,
                                    dimnames = list(NULL, paste0("ag", 1:10))),
                             two_sets, y),
                 "0/1 matrix of calls")
})

test_that("a reactivity object and its calls matrix agree", {
    set.seed(8)
    Y <- matrix(stats::rnorm(80 * 60), 80, 60,
                dimnames = list(NULL, paste0("ag", 1:60)))
    Y[1:40, 1:10] <- Y[1:40, 1:10] + 3
    r <- call_reactivity(Y, controls = 41:80)
    y <- rep(c(1, 0), each = 40)
    a <- burden_test(r, two_sets, y)
    b <- burden_test(r$calls, two_sets, y)
    expect_identical(as.data.frame(a), as.data.frame(b))
})

test_that("the two arms answer about the same sets", {
    # not the same question, so not the same p-value; what is checked is
    # that they agree on which sets exist and on the direction
    Z <- calls_matrix()
    Z[1:40, 1:10] <- stats::rbinom(400, 1, 0.5)
    y <- rep(c(1, 0), each = 40)
    b <- burden_test(Z, two_sets, y)
    k <- kernel_test(Z, two_sets, y, stages = 999, seed = 5)
    expect_setequal(b$set, k$set)
    expect_equal(b$rr[b$set == "target"] > 1,
                 k$direction[k$set == "target"] == "enriched")
})

test_that("the print method reports the conditioning", {
    Z <- calls_matrix()
    res <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    out <- paste(utils::capture.output(print(res)), collapse = " ")
    expect_match(out, "2 of 2 sets fitted on 80 sera")
    expect_match(out, "offset by the serum's total reactivity")
    out2 <- paste(utils::capture.output(
        print(burden_test(Z, two_sets, rep(c(1, 0), each = 40),
                          relative = FALSE))), collapse = " ")
    expect_match(out2, "array-wide level")
})

test_that("offset_check reports the coefficient the data would choose", {
    Z <- calls_matrix()
    Z[1:40, 1:10] <- stats::rbinom(400, 1, 0.5)
    res <- offset_check(Z, two_sets, rep(c(1, 0), each = 40))

    expect_s3_class(res, "antibodyome_offset_check")
    expect_equal(nrow(res), 2L)
    expect_true(all(c("b_logT", "se_logT", "p_unit", "p_unit_bh", "rr_fixed",
                      "p_fixed", "rr_free", "p_free") %in% names(res)))
    expect_true(all(res$se_logT > 0))
    expect_true(all(res$p_unit >= 0 & res$p_unit <= 1))

    # the fixed-coefficient columns must be burden_test()'s own numbers
    b <- burden_test(Z, two_sets, rep(c(1, 0), each = 40))
    j <- match(res$set, b$set)
    expect_equal(res$rr_fixed, b$rr[j], tolerance = 1e-10)
    expect_equal(res$p_fixed, b$p_lrt[j], tolerance = 1e-10)
})

test_that("offset_check recovers a coefficient it was given", {
    # counts generated proportional to breadth: the coefficient is 1 and the
    # offset is right. Counts of a fixed rate regardless of breadth: the
    # coefficient is 0 and the offset over-adjusts.
    set.seed(11)
    p <- 60
    # breadth varies within each group, so it is not collinear with it
    tot <- sample(14:40, 80, replace = TRUE)
    prop <- matrix(0L, 80, p, dimnames = list(NULL, paste0("ag", seq_len(p))))
    flat <- prop
    for (i in seq_len(80)) {
        prop[i, sample(p, tot[i])] <- 1L               # scales with breadth
        k <- stats::rbinom(1, 10, 0.3)                 # a rate of its own
        flat[i, sample(10, k)] <- 1L
        flat[i, 10 + sample(p - 10, tot[i] - k)] <- 1L
    }
    y <- rep(c(1, 0), each = 40)

    a <- offset_check(prop, two_sets["target"], y)
    b <- offset_check(flat, two_sets["target"], y)

    expect_lt(b$b_logT, a$b_logT)
    expect_gt(a$p_unit, 0.05)      # proportionality is not rejected
    expect_lt(b$p_unit, 0.01)      # a rate of its own is
})

test_that("the print method says whether the offset is close", {
    Z <- calls_matrix()
    out <- paste(utils::capture.output(
        print(offset_check(Z, two_sets, rep(c(1, 0), each = 40)))),
        collapse = " ")
    expect_match(out, "coefficient on log\\(T \\+ 1\\)")
    expect_match(out, "the offset asserts 1")
})
