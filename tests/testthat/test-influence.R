test_that("individual deletion refits ranks with the retained sera and group coding", {
    x <- simulate_antibodyome(n = 12, p = 10, seed = 777)
    sets <- list(z = c("P1","P3"), a = "P5", missing = "xyz")
    set.seed(76)
    state <- .Random.seed
    d <- panel_influence(x, sets, "group", "batch", measure = "ranks")
    expect_identical(state, .Random.seed)
    expect_output(print(d), "Deletion sensitivity")
    expect_equal(d$panels$set, names(sets))
    expect_equal(d$panels$attempted, rep(12L,3))
    expect_equal(d$panels$available, c(12,12,0))
    expect_true(is.na(d$panels$max_abs_change_mean[3]))
    expect_true(is.na(d$panels$sign_reversals[3]))
    expect_equal(unique(d$deletions$unit), x$metadata$sample_id)
    expect_equal(d$deletions$index, rep(1:12, each = 3))
    for (i in c(1,3,12)) {
        y <- subset(x, samples = seq_len(12) != i)
        ref <- panel_scores(y, sets, "group", "batch", measure = "ranks")
        r <- d$deletions[d$deletions$unit == x$metadata$sample_id[i], ]
        expect_equal(r$mean, ref$panels$delta_per_probe)
        expect_equal(r$change_mean, r$mean - d$panels$mean)
        expect_equal(r$rms[1], sqrt(mean(ref$probes$delta[1:2]^2)))
        expect_equal(r$rms[2], abs(r$mean[2]))
        expect_equal(r$change_rms, r$rms - d$panels$rms)
        expect_equal(r$status, ref$panels$status)
    }
    for (i in 1:2) {
        rows <- d$deletions[d$deletions$set == names(sets)[i], ]
        expect_equal(d$panels$max_abs_change_mean[i], max(abs(rows$change_mean)))
        expect_equal(d$panels$max_abs_change_rms[i], max(abs(rows$change_rms)))
        expect_equal(d$panels$sign_reversals[i], sum(rows$mean * d$panels$mean[i] < 0))
    }
})

test_that("deleting batches recomputes outside counts, reference and overlap", {
    x <- simulate_antibodyome(n = 40, p = 30, seed = 37)
    sets <- list(a = paste0("P",1:5), b = paste0("P",6:15))
    d <- panel_influence(x, sets, "group", "batch", unit = "batch",
                         condition = "outside", threshold = 1)
    expect_equal(d$panels$attempted, c(2,2))
    for (batch in unique(x$metadata$batch)) {
        y <- subset(x, samples = x$metadata$batch != batch)
        fit <- blocked_test(y, sets, "group", "batch", condition = "outside",
                            threshold = 1, B = 9)
        z <- d$deletions[d$deletions$unit == batch, ]
        expect_equal(z$n_overlap, fit$n_overlap)
        expect_equal(z$mean, fit$delta/fit$n_probes)
        expect_equal(z$remaining, rep(nrow(y$metadata), 2))
    }
})

test_that("deletions that break support or scaling remain visible", {
    y <- matrix(rep(c(0,0,0,1,2,3),3), 6, dimnames = list(letters[1:6],LETTERS[1:3]))
    x <- antibodyome(y, scale = "log")
    g <- rep(0:1,3)
    sets <- list(first = "A")
    d <- panel_influence(x, sets, g)
    expect_equal(d$deletions$status, rep(c("no_variation","zero_spread"), each = 3))
    expect_equal(d$panels$available, 3)
    expect_equal(d$panels$sign_reversals, 0)
    expect_true(all(is.na(d$deletions$mean[4:6])))
    e <- panel_influence(x, sets, g, unit = g)
    expect_true(all(e$deletions$status == "one_group"))
    expect_equal(e$panels$available, 0)
    f <- panel_influence(x, sets, g, unit = c(1,1,1,1,2,2), measure = "ranks")
    expect_equal(f$deletions$status, c("too_few_sera","no_variation"))
    h <- panel_influence(x, sets, g, strata = c(1,1,2,3,2,3), measure = "ranks")
    expect_equal(h$deletions$status[1:2], rep("no_overlap",2))
    expect_true(is.na(h$deletions$change_mean[1]))
})

test_that("invalid inputs are not reclassified as deletion failures", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1")
    expect_error(panel_influence(x, sets, "group", unit = rep(1, nrow(x$metadata))), "two distinct")
    expect_error(panel_influence(x, sets, "group", unit = "unknown"), "Unknown")
    expect_error(panel_influence(x, sets, "group", unit = rep(NA, nrow(x$metadata))), "Missing")
    expect_error(panel_influence(x, sets, "group", threshold = 3, measure = "ranks"), "Ranks")
    expect_error(panel_influence(x, sets, "group", condition = "outside", measure = "ranks"), "Ranks")
    x$intensities[1,1] <- NA
    expect_error(panel_influence(x, sets, "group"), "complete")
})

test_that("influence charts keep unavailable units visible", {
    skip_if_not_installed("ggplot2")
    x <- simulate_antibodyome(n = 12, p = 10)
    sets <- list(one = "P1", absent = "other")
    d <- panel_influence(x, sets, "group", measure = "ranks", unit = c(rep("A",10),"B","C"))
    expect_error(plot(d), "Specify")
    expect_error(plot(d, set = "absent"), "No available")
    p <- plot(d, set = "one", metric = "rms")
    expect_s3_class(p, "ggplot")
    layers <- ggplot2::ggplot_build(p)$data
    expect_equal(nrow(layers[[1]]), 2)
    expect_equal(nrow(layers[[3]]), 1)
})
