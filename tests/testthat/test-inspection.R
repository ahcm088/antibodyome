test_that("missing measurements are never counted as negative in the new workflow", {
    y <- matrix(c(NA,NA,NA,NA,1,1,1,NA,1,1,1,3), 4,
                dimnames = list(letters[1:4], LETTERS[1:3]))
    x <- antibodyome(y, scale = "log")
    qc <- quality_control(x, saturation = 3)
    expect_equal(qc$probes$missing, c(4,1,0))
    expect_equal(qc$probes$constant, c(NA,TRUE,FALSE))
    expect_equal(qc$probes$mad, c(NA,0,0))
    expect_equal(qc$samples$saturated, c(0,0,0,1))
    expect_equal(qc$samples$missing, c(1,1,1,2))
    expect_error(describe_repertoire(x), "Incomplete")
    expect_error(blocked_test(x, list(a = "A"), c(0,1,0,1)), "finite")
    expect_error(quality_control(x, saturation = NA_real_), "finite")
    expect_identical(x$intensities, y)
})

test_that("blocks expose lack of overlap without changing assignments", {
    x <- simulate_antibodyome(n = 12)
    b <- quality_control(x, "group", "batch")$blocks
    expect_equal(b$cases, c(3,3))
    expect_true(all(b$mixed))
    expect_equal(quality_control(x, "group")$blocks$controls, 6)
    expect_false(any(quality_control(x, "group", "group")$blocks$mixed))
    expect_error(quality_control(x, strata = "batch"), "group")
    expect_error(quality_control(x, "group", rep(NA,12)), "Missing")
    expect_error(quality_control(x, "unknown"), "Unknown")
})

test_that("reactivity description uses all sera and distinct probe denominators", {
    x <- simulate_antibodyome(effect = 3)
    ref <- call_reactivity(x$intensities, seq_len(40), threshold = 2)
    d <- describe_repertoire(x, threshold = 2)
    expect_equal(d$samples$reactive, unname(rowSums(ref$calls)))
    expect_equal(d$probes$prevalence, unname(colMeans(ref$calls)))
    expect_equal(sum(d$probes$reactive), sum(d$samples$reactive))
    expect_equal(d$samples$fraction, d$samples$reactive/30)
    expect_equal(sum(plot(d, plot = FALSE)$counts), 40)
    expect_equal(sum(plot(d, "prevalence", plot = FALSE)$counts), 30)
    expect_output(print(d), "Relative reactivity")
    expect_output(print(x), "Autoantibody")
    x$scale <- "linear"
    expect_error(describe_repertoire(x), "log-scale")
    expect_error(blocked_test(x, list(a = "P1"), "group"), "log-scale")
})

test_that("object tests preserve the complete matrix family exactly", {
    x <- simulate_antibodyome(effect = 3)
    a <- x$annotation
    a$symbol[2] <- "P1"
    x <- annotate_antigens(x, a)
    sets <- list(a = "P1", b = c("P3","P4"), absent = "missing")
    for (method in c("calls","ranks","outside")) {
        condition <- if (method == "outside") "outside" else "marginal"
        measure <- if (method == "ranks") "ranks" else "calls"
        direct <- blocked_test(x$intensities, sets, x$metadata$group,
                               x$metadata$batch, a$symbol, B = 99,
                               measure = measure, condition = condition)
        result <- blocked_test(x, sets, "group", "batch", B = 99,
                               measure = measure, condition = condition)
        expect_identical(result, direct)
        expect_equal(result$n_probes, c(2,2,0))
    }
    expect_error(blocked_test(x, sets, "group", symbols = a$symbol), "annotate")
})
