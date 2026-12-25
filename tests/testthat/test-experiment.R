test_that("metadata and annotation follow IDs, including repeated symbols", {
    y <- matrix(1:12, 4, dimnames = list(letters[1:4], c("03", "01", "02")))
    m <- data.frame(sample_id = rev(letters[1:4]), group = 4:1)
    a <- data.frame(probe_id = c("01","02","03"), symbol = c("A","B","A"))
    x <- antibodyome(y, m, a)
    expect_identical(x$metadata$group, 1:4)
    expect_identical(x$annotation$symbol, c("A","A","B"))
    expect_equal(summary(x)$antigens, 2)
    expect_true(validate_data(x))
    z <- subset(x, samples = c("d","a"), probes = "02")
    expect_identical(z$intensities, y[c("d","a"), "02", drop = FALSE])
    expect_identical(z$metadata$group, c(4L,1L))
    expect_identical(z$annotation$symbol, "B")
    expect_length(z$history, 2)
    expect_error(subset(x, samples = TRUE), "Selection")
    expect_error(subset(x, probes = "09"), "Unknown")
    expect_error(subset(x, samples = c("a","a")), "unique")
    b <- annotate_antigens(x, data.frame(row.names = colnames(y), panel = 1:3))
    expect_identical(b$annotation$symbol, x$annotation$symbol)
    expect_null(x$annotation$panel)
    expect_identical(x$intensities, y)
    expect_identical(antibodyome(as.data.frame(y))$intensities, y)
})

test_that("ambiguous inputs and corrupt objects fail early", {
    x <- simulate_antibodyome()
    y <- x$intensities
    m <- x$metadata
    expect_error(antibodyome(unname(y)), "sample_id")
    expect_error(antibodyome(y, data.frame(group = m$group)), "sample_id")
    expect_error(antibodyome(y, m[-1, ]), "match")
    m$sample_id[1] <- m$sample_id[2]
    expect_error(antibodyome(y, m), "unique")
    expect_error(antibodyome(y, assay = 1L), "SummarizedExperiment")
    colnames(y)[1] <- " "
    expect_error(antibodyome(y), "probe_id")
    y[1,1] <- Inf
    expect_error(antibodyome(y), "Infinite")
    x$metadata <- x$metadata[nrow(x$metadata):1, ]
    expect_error(validate_data(x), "aligned")
    expect_error(blocked_test(x, list(a = "P1"), "group"), "aligned")
})

test_that("delimited data preserve exact IDs including leading zeroes", {
    f <- tempfile()
    m <- tempfile()
    a <- tempfile()
    on.exit(unlink(c(f,m,a)))
    writeLines(c("sample_id,01,anti-A,03","001,1,2,NA","002,3,4,"), f)
    writeLines(c("sample_id,group,batch","002,0,1","001,1,01"), m)
    writeLines(c("probe_id,symbol","anti-A,09","03,11","01,09"), a)
    x <- read_antibodyome(f, m, a)
    expect_identical(rownames(x$intensities), c("001","002"))
    expect_identical(x$annotation$probe_id, c("01","anti-A","03"))
    expect_identical(x$annotation$symbol, c("09","09","11"))
    expect_equal(x$metadata$group, c(1,0))
    expect_identical(x$metadata$batch, c("01","1"))
    expect_equal(summary(x)$missing, 2)
    writeLines(c("sample_id,01","001,text"), f)
    expect_error(read_antibodyome(f), "Non-numeric")
    writeLines(c("sample_id,01,01","001,1,2"), f)
    expect_error(read_antibodyome(f), "unique")
})

test_that("SummarizedExperiment orientation and assay choice are explicit", {
    skip_if_not_installed("SummarizedExperiment")
    x <- simulate_antibodyome(n = 12, p = 7)
    a <- t(x$intensities)
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(signal = a, second = a + 2), colData = x$metadata,
        rowData = x$annotation)
    expect_error(antibodyome(se), "Choose one assay")
    y <- antibodyome(se, assay = "signal", scale = "log")
    expect_identical(y$intensities, x$intensities)
    expect_identical(y$metadata, x$metadata)
    expect_identical(y$annotation, x$annotation)
    expect_identical(antibodyome(se, assay = 2)$intensities, x$intensities + 2)
    one <- SummarizedExperiment::SummarizedExperiment(assays = list(signal = a))
    expect_identical(antibodyome(one)$intensities, x$intensities)
})

test_that("simulations are local and effects differ only in targeted cells", {
    set.seed(101)
    state <- .Random.seed
    x <- simulate_antibodyome(seed = 123)
    z <- simulate_antibodyome(seed = 123, effect = 3)
    expect_identical(state, .Random.seed)
    expected <- x$intensities
    expected[,1:2] <- expected[,1:2] + x$metadata$group * 3
    expect_identical(z$intensities, expected)
    expect_error(simulate_antibodyome(p = -1), "Invalid")
    expect_error(simulate_antibodyome(effect = Inf), "Invalid")
})
