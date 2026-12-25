test_that("one call runs the prespecified joint family with a shared design", {
    x <- simulate_antibodyome(n = 40, p = 50, effect = 1)
    sets <- list(one = c("P1","P2"), other = "P10", absent = "none")
    set.seed(211)
    before <- .Random.seed
    fit <- test_panels(x, sets, "group", "batch", measure = "both", B = 499,
                       seed = 11, threshold = 1.5, alpha = .04, conf.level = .9)
    expect_identical(before, .Random.seed)
    a <- blocked_test(x, sets, "group", "batch", B = 499, seed = 11, threshold = 1.5)
    b <- blocked_test(x, sets, "group", "batch", B = 499, seed = 11, measure = "ranks")
    expect_identical(fit$tests, list(calls = a, ranks = b))
    expected <- permutation_diagnostics(a, b, alpha = .04, conf.level = .9)
    d <- fit$results
    expect_identical(d[names(expected)], expected)
    expect_equal(fit$budget, permutation_budget(3, 2, .04, .9))
    expect_equal(fit$seed, 11)
    expect_equal(d$tests, rep(12, 12))
    expect_equal(d$holm, p.adjust(d$p, "holm"))
    expect_true(all(is.na(d$threshold[d$measure == "ranks"])))
    expect_true(all(d$threshold[d$measure == "calls"] == 1.5))
    expect_true(all(d$status[d$set == "absent"] == "no_probes"))
    expect_true(all(d$precision[d$set == "absent"] == "unsupported"))
    expect_true(all(d$holm[d$set == "absent"] == 1))
    expect_true(all(is.na(d$delta[d$score == "skat"])))
    for (m in c("calls", "ranks")) {
        s <- fit$support[[m]]$panels
        expect_equal(d$n_varying[d$measure == m], rep(s$n_varying, 2))
        expect_equal(d$status[d$measure == m], rep(s$status, 2))
    }
    expect_output(print(fit), "12 tests in one Holm family")
})

test_that("single measurement uses only the requested family", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1")
    f <- test_panels(x, sets, "group", "batch", measure = "ranks", B = 99)
    expect_named(f$tests, "ranks")
    expect_named(f$support, "ranks")
    expect_equal(f$results$tests, c(2,2))
    expect_equal(f$results$holm, c(f$tests$ranks$holm_burden, f$tests$ranks$holm_skat))
    a <- test_panels(x, sets, "group", "group", condition = "outside", B = 99)
    expect_named(a$tests, "calls")
    expect_true(all(a$results$status == "no_overlap"))
    expect_true(all(a$results$precision == "unsupported"))
    expect_true(all(is.na(a$results$holm_lower)))
    expect_true(all(a$results$holm == 1))
})

test_that("limits of the requested family are explicit before testing", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1")
    expect_warning(f <- test_panels(x, sets, "group", measure = "both", B = 78), "B >= 79")
    expect_false(any(f$results$reaches_first_cutoff))
    expect_false(any(f$results$reject))
    expect_error(test_panels(x, sets, "group", measure = "ranks", threshold = 1), "threshold")
    expect_error(test_panels(x, sets, "group", measure = "both", condition = "outside"), "calls")
    expect_error(test_panels(x, sets, "group", B = 0), "budget")
    expect_error(test_panels(x, sets, "group", seed = -1), "seed")
    expect_error(test_panels(x, sets, "group", alpha = 1), "alpha")
    expect_error(test_panels(x, sets, "group", conf.level = 0), "conf.level")
})

test_that("Monte Carlo plots include the full family even without overlap", {
    skip_if_not_installed("ggplot2")
    x <- simulate_antibodyome()
    sets <- list(one = "P1", absent = "other")
    fit <- test_panels(x, sets, "group", measure = "both", B = 499)
    p <- plot(fit)
    expect_s3_class(p, "ggplot")
    layers <- ggplot2::ggplot_build(p)$data
    expect_equal(nrow(layers[[2]]), 4)
    expect_equal(nrow(layers[[3]]), 8)
    empty <- test_panels(x, sets, "group", "group", B = 99)
    layers <- ggplot2::ggplot_build(plot(empty))$data
    expect_equal(nrow(layers[[2]]), 0)
    expect_equal(nrow(layers[[3]]), 4)
})
