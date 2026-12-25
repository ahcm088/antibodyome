test_that("probe scores reconstruct observed blocked statistics and contrasts", {
    x <- simulate_antibodyome(n = 40, p = 30, seed = 717)
    sets <- list(one = paste0("P", 1:8), two = c("P5", "P10", "P11"), missing = "other")
    b <- rep(1:3, length.out = 40)
    g <- as.integer(seq_len(40) %% 4 == 0)
    g[b == 3] <- 1
    for (mode in c("calls", "ranks", "outside")) {
        measure <- if (mode == "ranks") mode else "calls"
        condition <- if (mode == "outside") mode else "marginal"
        args <- list(x = x, sets = sets, group = g, strata = b,
                     measure = measure, condition = condition)
        if (measure == "calls") args$threshold <- .7
        z <- do.call(panel_scores, args)
        fit <- do.call(test_panels, c(args, list(B = 199)))
        expect_identical(fit$scores[[measure]], z)
        expect_identical(fit$support[[measure]], do.call(panel_support, args))
        expect_equal(z$panels$delta, fit$tests[[measure]]$delta)
        m <- blocked_measurements(x$intensities, measure, .7)
        for (i in 1:2) {
            a <- m[, colnames(m) %in% sets[[i]], drop = FALSE]
            block <- if (condition == "outside") interaction(b, rowSums(m)-rowSums(a)) else b
            v <- g - stats::ave(g, block, FUN = mean)
            u <- as.numeric(crossprod(a, v))
            d <- z$probes[z$probes$set == names(sets)[i], ]
            s <- z$panels[i, ]
            expect_gt(sum(v^2), 0)
            expect_equal(d$score, u)
            expect_equal(d$delta, u / sum(v^2))
            expect_equal(s$delta, sum(d$delta))
            expect_equal(d$skat_contribution, u^2)
            expect_equal(s$burden, sum(u)^2)
            expect_equal(s$skat, sum(u^2))
            expect_equal(s$mean_component, sum(u)^2 / ncol(a))
            expect_equal(s$dispersion_component, sum((u - mean(u))^2))
            expect_equal(s$skat, s$mean_component + s$dispersion_component)
            if (s$skat > 0) expect_equal(sum(d$skat_fraction), 1)
        }
    }
})

test_that("the same SKAT can accompany exact cancellation or aligned effects", {
    a <- c(1,1,2,4,5,6)
    y <- cbind(A = a, B = a, C = -a, D = 0, E = 0, F = 0, G = 0)
    rownames(y) <- paste0("S",1:6)
    ann <- data.frame(probe_id = colnames(y), symbol = c("same","same","opp","fixed","E","F","G"))
    x <- antibodyome(y, annotation = ann, scale = "log")
    sets <- list(aligned = "same", opposed = c("same","opp"), fixed = "fixed")
    g <- rep(0:1, each = 3)
    z <- panel_scores(x, sets, g, measure = "ranks")
    expect_output(print(z), "Observed scores")
    expect_equal(z$panels$mean_fraction, c(1, 1/9, NA_real_))
    expect_equal(z$panels$dispersion_component[1], 0)
    expect_equal(z$probes$probe_id, c("A","B","A","B","C","D"))
    expect_equal(z$probes$skat_fraction, c(.5,.5,1/3,1/3,1/3,NA_real_))
    expect_equal(z$panels$skat[3], 0)
    x <- antibodyome(y, scale = "log")
    sets <- list(aligned = c("A","B"), opposed = c("A","C"))
    z <- panel_scores(x, sets, g, measure = "ranks")
    expect_equal(z$panels$mean_fraction, c(1,0))
    expect_equal(z$panels$burden[2], 0)
    expect_equal(z$panels$skat[1], z$panels$skat[2])
    expect_equal(z$panels$delta, c(1,0))
    rev <- panel_scores(x, sets, 1-g, measure = "ranks")
    expect_equal(rev$probes$score, -z$probes$score)
    expect_equal(rev$panels$skat, z$panels$skat)
    expect_equal(rev$panels$burden, z$panels$burden)
})

test_that("scores retain unavailable contrasts without assigning fictitious effects", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1", absent = "none")
    set.seed(37)
    before <- .Random.seed
    d <- panel_scores(x, sets, "group", "group")
    expect_identical(.Random.seed, before)
    expect_equal(d$panels$status, c("no_overlap","no_probes"))
    expect_true(all(is.na(d$panels$delta)))
    expect_true(all(is.na(d$panels$mean_fraction)))
    expect_true(all(is.na(d$probes$score)))
    expect_true(all(is.na(d$probes$delta)))
    expect_equal(nrow(panel_scores(x, sets[2], "group")$probes), 0)
    expect_error(panel_scores(x, sets, "group", threshold = 3, measure = "ranks"), "Ranks")
    expect_error(panel_scores(x, sets, "group", condition = "outside", measure = "ranks"), "Ranks")
    expect_error(panel_scores(x, sets, "unknown"), "Unknown")
})

test_that("score graphics retain zero contributions and require an available panel", {
    skip_if_not_installed("ggplot2")
    x <- simulate_antibodyome()
    sets <- list(one = paste0("P",1:6), absent = "X")
    d <- panel_scores(x, sets, "group", measure = "ranks")
    expect_error(plot(d), "Specify")
    expect_error(plot(d, set = "absent"), "no_probes")
    p <- plot(d, set = "one")
    expect_s3_class(p, "ggplot")
    expect_equal(nrow(ggplot2::ggplot_build(p)$data[[3]]), 6)
    s <- panel_scores(x, sets[1], "group", threshold = 1e6)
    expect_equal(nrow(ggplot2::ggplot_build(plot(s))$data[[3]]), 6)
})
