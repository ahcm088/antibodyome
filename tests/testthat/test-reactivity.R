make_array <- function(n = 40, p = 120, seed = 1) {
    set.seed(seed)
    matrix(stats::rnorm(n * p), n, p,
           dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
}

test_that("the scale comes from the controls, not from everyone", {
    Y <- make_array()
    Y[1:20, 1:10] <- Y[1:20, 1:10] + 6      # cases react strongly
    ctrl <- 21:40
    r <- call_reactivity(Y, controls = ctrl)
    # a scale estimated on all samples would be inflated by the cases and
    # would hide the very signal being looked for
    all_scale <- apply(Y, 2, stats::mad)
    expect_lt(mean(r$scale[1:10]), mean(all_scale[1:10]))
    expect_true(all(r$richness[1:20] > 0))
})

test_that("centring removes the serum's level but not its count", {
    Y <- make_array()
    Y[1:10, ] <- Y[1:10, ] + 3              # ten sera shifted bodily
    Y[31:40, 1:30] <- Y[31:40, 1:30] + 6    # ten sera genuinely broad
    r <- call_reactivity(Y, controls = 11:30)
    # the bodily shift is absorbed: those sera are not called broad
    expect_lt(mean(r$richness[1:10]), mean(r$richness[31:40]))
    # and the median z of every serum is zero by construction
    expect_equal(unname(apply(r$z, 1, stats::median)), rep(0, nrow(Y)),
                 tolerance = 1e-8)
})

test_that("richness survives centring and is what downstream tests need", {
    Y <- make_array()
    Y[1:20, 1:40] <- Y[1:20, 1:40] + 6
    r <- call_reactivity(Y, controls = 21:40)
    expect_equal(r$richness, rowSums(r$calls))
    # two groups can share a median z of zero and still differ in breadth
    expect_equal(unname(apply(r$z, 1, stats::median)), rep(0, nrow(Y)),
                 tolerance = 1e-8)
    expect_gt(mean(r$richness[1:20]), mean(r$richness[21:40]))
})

test_that("the scale floor stops near-constant controls exploding", {
    Y <- make_array()
    Y[21:40, 1] <- 0                        # one antigen, controls identical
    Y[1, 1] <- 0.01                         # and a trivial case value
    floored <- call_reactivity(Y, controls = 21:40)
    expect_gt(floored$n_floored, 0)
    expect_true(is.finite(floored$z[1, 1]))
    expect_identical(floored$calls[1, 1], 0L)
    unfloored <- suppressWarnings(
        call_reactivity(Y, controls = 21:40, mad_floor = 0))
    expect_false(is.finite(unfloored$z[1, 1]))
})

test_that("controls may be given as logical, index or name", {
    Y <- make_array()
    lg <- rep(c(FALSE, TRUE), each = 20)
    a <- call_reactivity(Y, controls = lg)
    b <- call_reactivity(Y, controls = 21:40)
    d <- call_reactivity(Y, controls = rownames(Y)[21:40])
    expect_equal(a$z, b$z)
    expect_equal(a$z, d$z)
})

test_that("bad input is refused rather than guessed at", {
    Y <- make_array()
    expect_error(call_reactivity(Y, controls = rep(TRUE, 3)), "length nrow")
    expect_error(call_reactivity(Y, controls = 1:2), "at least 3 controls")
    expect_error(call_reactivity(Y, controls = c(1, 500)), "outside 1:")
    expect_error(call_reactivity(Y, controls = "nope"), "not found in rownames")
    expect_error(call_reactivity(unname(Y), controls = 21:40), "column names")
    expect_error(call_reactivity(Y, controls = 21:40, mad_floor = 1),
                 "in \\[0, 1\\)")
})

test_that("the print method reports the choices that were made", {
    Y <- make_array()
    r <- call_reactivity(Y, controls = 21:40)
    out <- paste(utils::capture.output(print(r)), collapse = " ")
    expect_match(out, "40 sera x 120 antigens")
    expect_match(out, "centred on its median z")
    r2 <- call_reactivity(Y, controls = 21:40, center = FALSE)
    expect_match(paste(utils::capture.output(print(r2)), collapse = " "),
                 "NOT centred")
})

test_that("sera can be selected and antigens cannot", {
    Y <- make_array()
    r <- call_reactivity(Y, controls = 21:40)
    keep <- c(1:5, 21:25)

    s <- r[keep, ]
    expect_s3_class(s, "antibodyome_reactivity")
    expect_equal(nrow(s$z), 10L)
    expect_equal(ncol(s$z), ncol(r$z))
    expect_identical(s$z, r$z[keep, , drop = FALSE])
    expect_identical(s$calls, r$calls[keep, , drop = FALSE])
    expect_identical(unname(s$richness), unname(r$richness[keep]))
    # the scale and the calls are not recomputed from the arm
    expect_identical(s$scale, r$scale)
    expect_identical(s$threshold, r$threshold)

    expect_identical(r[rownames(Y)[keep], ]$z, s$z)
    expect_identical(r[seq_len(nrow(Y)) %in% keep, ]$z, s$z)
    expect_identical(r[, ]$z, r$z)

    expect_error(r[keep, 1:10], "antigens cannot be dropped")
    expect_error(r[500, ], "outside 1:")
})

test_that("a selected arm gives the same test as subsetting by hand", {
    Y <- make_array()
    r <- call_reactivity(Y, controls = 21:40)
    keep <- c(1:10, 21:30)
    sets <- list(target = colnames(Y)[1:10], other = colnames(Y)[11:20])
    y <- rep(c(1, 0), each = 10)

    a <- kernel_test(r[keep, ], sets, y, stages = 199, seed = 4)
    b <- kernel_test(r$calls[keep, , drop = FALSE], sets, y, stages = 199,
                     seed = 4)
    expect_identical(as.data.frame(a), as.data.frame(b))
})
