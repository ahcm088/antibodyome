test_that("normalization preserves the original, order and subset keys", {
    x <- simulate_antibodyome()
    y <- x$intensities
    expect_identical(normalize_array(x), x)
    z <- normalize_array(x, "median")
    expect_identical(z$original$intensities, y)
    expect_identical(x$intensities, y)
    expect_null(x$original)
    expect_equal(unname(apply(z$intensities, 1, median)),
                 rep(median(apply(y, 1, median)), nrow(y)))
    w <- subset(z, samples = c("S3","S1"), probes = "P4")
    expect_identical(w$original$intensities, y[c("S3","S1"), "P4", drop = FALSE])
    w$original$intensities <- y
    expect_error(validate_data(w), "aligned")
    expect_identical(z$history[[2]]$method, "median")
    expect_identical(normalize_array(z, "quantile")$original$intensities, y)
})

test_that("log2 and technical reference transformations are explicit", {
    y <- rbind(s1 = c(a = 1, b = 2, c = 4), s2 = c(a = 2, b = 8, c = 16))
    x <- antibodyome(y, scale = "linear")
    expect_error(normalize_array(x, "median"), "log-scale")
    z <- normalize_array(x, "reference", "a", log2_offset = 0)
    expect_equal(z$intensities, log2(y) + c(0.5, -0.5))
    expect_equal(z$original$scale, "linear")
    expect_equal(z$scale, "log")
    expect_error(normalize_array(z, "reference"), "reference")
    expect_error(normalize_array(z, "reference", "bad"), "Unknown")
    expect_error(normalize_array(z, "median", "a"), "reference")
    expect_error(normalize_array(z, log2_offset = 1), "linear")
    x$intensities[1,1] <- 0
    expect_error(normalize_array(x, log2_offset = 0), "positive")
    expect_equal(normalize_array(x, log2_offset = 1)$intensities, log2(x$intensities + 1))
    x$intensities[1,1] <- NA_real_
    expect_error(normalize_array(x, log2_offset = 1), "Incomplete")
})

test_that("quantile normalization averages tied positions and preserves IDs", {
    y <- rbind(s1 = c(a = 1, b = 5, c = 1), s2 = c(a = 8, b = 4, c = 2))
    x <- antibodyome(y, scale = "log")
    z <- normalize_array(x, "quantile")
    expect_equal(z$history[[2]]$target, c(1.5, 2.5, 6.5))
    expected <- y
    expected[1, ] <- c(2, 6.5, 2)
    expected[2, ] <- c(6.5, 2.5, 1.5)
    expect_equal(z$intensities, expected)
    single <- normalize_array(subset(x, probes = "a"), "quantile")
    expect_equal(as.numeric(single$intensities), c(4.5,4.5))
    one <- subset(x, samples = "s1")
    expect_equal(normalize_array(one, "quantile")$intensities, one$intensities)
    revx <- subset(x, probes = rev(colnames(y)))
    expect_equal(normalize_array(revx, "quantile")$intensities, expected[,3:1])
})

test_that("a known common shift disappears after median and quantile normalization", {
    y <- rbind(s1 = c(a = 1, b = 2, c = 4), s2 = c(a = 4, b = 5, c = 7))
    x <- antibodyome(y, scale = "log")
    out <- compare_normalizations(x, c("a", "b"), c(0,1), reference = "c")
    expect_equal(out$global, c(3,0,0,0))
    expect_equal(out$panel, c(3,0,0,0))
    expect_error(compare_normalizations(x, "a", c(FALSE,FALSE)), "Both groups")
    expect_error(compare_normalizations(x, "d", c(0,1)), "Unknown")
})

test_that("batch, drift, coverage and technical replicates are distinguished", {
    y <- rbind(s1 = c(a = 1,b = 2,c = 3), s2 = c(a = 2,b = 3,c = 4),
               s3 = c(a = 3,b = 4,c = 5), s4 = c(a = NA,b = 1,c = 1))
    x <- antibodyome(y, annotation = data.frame(probe_id = letters[1:3],
                                                symbol = c("A","A","B")))
    g <- c(0,0,0,1)
    qc <- quality_control(x, g, batch = g, run_order = 1:4,
                          replicates = c("R","R","S","S"),
                          sets = list(panel = c("A","A","C")))
    expect_false(any(qc$batches$mixed))
    expect_output(print(qc), "cannot be separated")
    expect_identical(qc$samples$run_order, 1:4)
    expect_equal(qc$samples$group, g)
    expect_equal(qc$batches$order_rho, c(1,NA))
    expect_true(all(is.na(qc$batches$group_order_rho)))
    expect_equal(qc$replicates$observed, c(3,2))
    expect_equal(qc$replicates$rho, c(1,NA))
    expect_equal(qc$replicates$median_abs_diff[1], 1)
    expect_equal(qc$coverage$matched, 1)
    expect_equal(qc$coverage$fraction, 0.5)
    expect_equal(qc$coverage$probes, 2)
    expect_equal(nrow(quality_control(x, replicates = 1:4)$replicates), 0)
    expect_equal(nrow(quality_control(x, replicates = c(1,1,1,2))$replicates), 3)
    expect_error(quality_control(x, run_order = c(1:3,NA)), "finite")
    expect_error(quality_control(x, batch = c("x","y","z","")), "Missing")
    expect_error(quality_control(x, sets = list("A")), "Set names")
    x$intensities[,] <- NA_real_
    expect_true(all(is.na(quality_control(x)$samples$level_z)))
    expect_error(plot(quality_control(x)), "No sample medians")
})

test_that("diversity uses nonnegative weights and keeps zeros distinct from missing", {
    y <- rbind(equal = c(1,1,1), single = c(0,0,2), absent = c(0,0,0),
               partial = c(1,NA,1), missing = c(NA,NA,NA))
    colnames(y) <- letters[1:3]
    x <- antibodyome(y, scale = "linear")
    expect_error(repertoire_diversity(x), "Incomplete")
    d <- repertoire_diversity(x, "observed")
    expect_equal(d$coverage, c(1,1,1,2/3,0))
    expect_equal(d$hill0, c(3,1,0,2,NA))
    expect_equal(d$shannon, log(c(3,1,NA,2,NA)))
    expect_equal(d$hill1, c(3,1,NA,2,NA))
    expect_equal(d$hill2, d$hill1)
    expect_equal(d$simpson, c(1/3,1,NA,1/2,NA))
    expect_equal(d$gini, c(0,2/3,NA,0,NA))
    y <- rbind(a = c(A = 1, B = 3), b = c(A = 2, B = 6))
    d <- repertoire_diversity(antibodyome(y, scale = "linear"))
    expect_equal(d$hill2, c(1.6,1.6))
    expect_equal(d$gini, c(.25,.25))
    expect_error(repertoire_diversity(antibodyome(y, scale = "log")), "linear")
    expect_error(repertoire_diversity(antibodyome(-y, scale = "linear")), "nonnegative")
})
