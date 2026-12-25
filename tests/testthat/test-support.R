test_that("support moments match enumeration with uneven, interleaved and pure blocks", {
    x <- simulate_antibodyome(n = 10, p = 10, seed = 111)
    g <- c(1,0,0,1,0,0,1,0,1,1)
    b <- c("a","b","a","b","a","b","b","b","c","c")
    # 1/3 cases in a, 2/5 in b and 2/2 in c.
    labels <- do.call(cbind, lapply(which(b == "a"), function(i)
        utils::combn(which(b == "b"), 2, function(j)
            as.integer(seq_along(b) %in% c(i, j, 9, 10)))))
    v <- labels - rowMeans(labels)
    sets <- list(all = x$annotation$symbol)
    for (method in c("calls", "ranks")) {
        s <- if (method == "calls")
            panel_support(x, sets, g, b, threshold = .5) else
            panel_support(x, sets, g, b, measure = method)
        M <- blocked_measurements(x$intensities, method, .5)
        scores <- crossprod(M, v)
        expect_equal(s$panels$expected_burden, mean(colSums(scores)^2))
        expect_equal(s$panels$expected_skat, mean(colSums(scores^2)))
        expect_equal(s$panels$n_overlap, 8)
        expect_equal(s$panels$n_mixed, 2)
        expect_equal(s$panels$weight, 2/3 + 6/5)
        expect_equal(s$panels$log10_allocations, log10(ncol(labels)))
        expect_equal(s$blocks$cases, c(1, 2, 2))
        expect_equal(s$blocks$controls, c(2, 3, 0))
        expect_equal(s$probes$varying, unname(apply(scores, 1, stats::var) > 1e-15))
    }
})

test_that("constant totals, ties and replicated symbols differ from missing probes", {
    a <- c(1, 1, 3, 4, 5, 6)
    y <- cbind(A = a, B = -a, C = 0)
    rownames(y) <- paste0("s", 1:6)
    ann <- data.frame(probe_id = colnames(y), symbol = c("same","same","other"))
    x <- antibodyome(y, annotation = ann, scale = "log")
    sets <- list(pair = c("same", "same", "missing"), fixed = "other", absent = "X")
    g <- rep(0:1, 3)
    s <- panel_support(x, sets, g, measure = "ranks")
    expect_equal(s$panels$status, c("constant_total", "no_variation", "no_probes"))
    expect_equal(s$panels$n_varying, c(2, 0, 0))
    expect_equal(s$panels$matched, c(1, 1, 0))
    expect_equal(s$panels$requested, c(2, 1, 1))
    expect_equal(s$panels$expected_burden, c(0, 0, NA_real_))
    expect_gt(s$panels$expected_skat[1], 0)
    expect_true(is.na(s$panels$expected_skat[3]))
    expect_equal(s$probes$probe_id, colnames(y))
    expect_equal(blocked_test(x, sets, g, B = 99, measure = "ranks")$p_burden, rep(1, 3))
    expect_output(print(s), "constant_total")
    expect_equal(nrow(panel_support(x, sets[3], g, measure = "ranks")$probes), 0)
})

test_that("outside support is panel-specific and agrees with the tests", {
    y <- matrix(rep(1:20, 8), 20, dimnames = list(paste0("s",1:20), letters[1:8]))
    y[1:4, 2] <- 200
    g <- seq_len(20) <= 4
    x <- antibodyome(y, scale = "log")
    sets <- list(A = "a", B = "b", missing = "x")
    s <- panel_support(x, sets, g, condition = "outside")
    fit <- blocked_test(x, sets, g, condition = "outside", B = 19)
    expect_equal(s$panels$n_overlap, c(0, 20, 0))
    expect_equal(s$panels$n_overlap, fit$n_overlap)
    expect_equal(s$panels$n_probes, fit$n_probes)
    expect_equal(s$panels$status, c("no_overlap", "variable_total", "no_probes"))
    expect_equal(s$panels$n_blocks, c(2, 1, 2))
    expect_true(is.na(s$panels$expected_burden[1]))
    expect_equal(s$panels$log10_allocations[1], 0)
    expect_equal(s$blocks$outside[s$blocks$set == "A"], c(1, 0))
    # Global variation entirely between mixed blocks contributes nothing.
    b <- rep(1:2, c(4, 16))
    s <- panel_support(x, sets, rep(0:1, 10), b)
    expect_equal(s$panels$status[2], "no_variation")
})

test_that("support preserves RNG and respects the blocked data contract", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1")
    set.seed(14)
    before <- .Random.seed
    s <- panel_support(x, sets, "group", "batch")
    expect_identical(.Random.seed, before)
    expect_equal(s$panels$n_overlap, blocked_test(x, sets, "group", "batch", B = 9)$n_overlap)
    expect_error(panel_support(x, sets, "group", measure = "ranks", threshold = 3), "Ranks")
    expect_error(panel_support(x, sets, "group", measure = "ranks", condition = "outside"), "Ranks")
    expect_error(panel_support(x, sets, "group", threshold = NA), "threshold")
    expect_error(panel_support(x, sets, "group", rep(NA, nrow(x$metadata))), "Missing")
    expect_error(panel_support(x, list("x"), "group"), "Set names")
    expect_error(panel_support(x, NULL, "group"), "named list")
    expect_error(panel_support(x, sets, "foo"), "Unknown")
    x$scale <- "linear"
    expect_error(panel_support(x, sets, "group"), "log-scale")
    x$scale <- "log"
    x$intensities[1,1] <- NA
    expect_error(panel_support(x, sets, "group"), "complete")
})

test_that("support graphics retain unavailable panels", {
    skip_if_not_installed("ggplot2")
    s <- panel_support(simulate_antibodyome(), list(one = "P1", absent = "x"), "group")
    p <- plot(s)
    expect_s3_class(p, "ggplot")
    expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]), 6)
    expect_equal(sum(is.na(p$data$fraction)), 1)
})
