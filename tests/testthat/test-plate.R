make_plate <- function(n = 30, p = 64, seed = 3) {
    set.seed(seed)
    Y <- matrix(stats::rnorm(n * p), n, p,
                dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
    Y[1:10, 1:5] <- Y[1:10, 1:5] + 6
    Y
}

test_that("the state before centring is recovered, not recomputed", {
    # If the figure re-derived the reference it could drift from the test it
    # illustrates. centred + shift must return the scaled state exactly.
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    expect_identical(unname(r$shift), unname(apply(
        sweep(sweep(Y, 2, r$location, "-"), 2, r$scale, "/"), 1,
        stats::median)))
    v <- plate_view(r, synthetic_layout(colnames(Y), block_size = c(8, 8)),
                    serum = "s1", measured = Y)
    scaled <- v$panels$scaled$grid[!is.na(v$panels$scaled$grid)]
    centred <- v$panels$centred$grid[!is.na(v$panels$centred$grid)]
    expect_equal(scaled - centred, rep(r$shift[["s1"]], length(scaled)))
})

test_that("the drawn values are the reactivity object's own", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    v <- plate_view(r, l, serum = "s3", measured = Y)
    expect_identical(sort(v$panels$centred$grid[!is.na(v$panels$centred$grid)]),
                     sort(unname(r$z["s3", ])))
    expect_identical(sort(unique(v$panels$call$grid[!is.na(v$panels$call$grid)])),
                     sort(unique(as.numeric(r$calls["s3", ]))))
    expect_identical(v$n_calls, sum(r$calls["s3", ]))
})

test_that("a stage the object cannot supply is refused, not invented", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    # without the measurements there is no deposited-value stage
    v <- plate_view(r, l, serum = "s1")
    expect_false("measured" %in% names(v$panels))
    expect_error(plate_view(r, l, serum = "s1", stage = "measured"),
                 "pass `measured`")
    # an uncentred object has no centred stage
    u <- call_reactivity(Y, controls = 11:30, center = FALSE)
    expect_error(plate_view(u, l, serum = "s1", stage = "centred"),
                 "not centred")
    expect_error(plate_view(r, l, serum = "s1", measured = Y[, 1:10]),
                 "must be the matrix")
    expect_error(plate_view(r, l, serum = c("s1", "s2")), "exactly one serum")
    expect_error(plate_view(r, "not a layout", serum = "s1"), "probe_layout")
})

test_that("probes the layout omits leave bare glass", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    half <- synthetic_layout(colnames(Y)[1:32], block_size = c(8, 8))
    v <- plate_view(r, half, serum = "s1", measured = Y)
    expect_identical(v$n_probes, 32L)
    expect_identical(sum(!is.na(v$panels$call$grid)), 32L)
})

test_that("an illustrative layout marks the view and every panel", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    v <- plate_view(r, synthetic_layout(colnames(Y), block_size = c(8, 8)),
                    serum = "s1", measured = Y)
    expect_false(v$measured_layout)
    expect_true(any(grepl("ILLUSTRATIVE", capture.output(print(v)))))

    real <- probe_layout(colnames(Y), block = rep(1:4, each = 16),
                         row = rep(rep(1:4, each = 4), 4),
                         column = rep(1:4, 16))
    w <- plate_view(r, real, serum = "s1", measured = Y)
    expect_true(w$measured_layout)
    expect_false(any(grepl("ILLUSTRATIVE", capture.output(print(w)))))
})

test_that("the block of a probe is what zoom wants", {
    l <- synthetic_layout(sprintf("p%02d", 1:40), block_size = c(5, 4))
    b <- probe_block(l, c("p03", "p25"))
    expect_identical(unname(b), c(1L, 2L))
    expect_identical(names(b), c("p03", "p25"))
    expect_identical(length(probe_block(l)), 40L)
    expect_error(probe_block(l, "nope"), "does not place")
    expect_error(probe_block("not a layout"), "probe_layout")
})

test_that("the key reads its limits from the view, not from the caller", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    v <- plate_view(r, synthetic_layout(colnames(Y), block_size = c(8, 8)),
                    serum = "s1", measured = Y, z_limit = 8)
    expect_identical(v$panels$centred$limits, c(-8, 8))
    f <- tempfile(fileext = ".png")
    grDevices::png(f, 600, 200)
    op <- graphics::par(mfrow = c(1, 3))
    expect_silent(plate_legend(v, "centred"))
    expect_silent(plate_legend(v, "measured"))
    expect_silent(plate_legend(v, "call"))
    graphics::par(op)
    grDevices::dev.off()
    expect_gt(file.size(f), 0)
    expect_error(plate_legend(v, "nonsense"), "one stage the view holds")
    expect_error(plate_legend(v, c("call", "centred")), "one stage")
    expect_error(plate_legend("not a view", "call"), "plate_view")
})

test_that("the figure draws, zooms and marks without error", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    l <- probe_layout(colnames(Y), block = rep(1:4, each = 16),
                      row = rep(rep(1:4, each = 4), 4), column = rep(1:4, 16))
    v <- plate_view(r, l, serum = "s1", measured = Y)
    f <- tempfile(fileext = ".png")
    grDevices::png(f, 900, 300)
    op <- graphics::par(mfrow = c(1, 3))
    expect_silent(plot(v, stage = c("measured", "centred", "call")))
    expect_silent(plot(v, zoom = 1, mark = "ag1", stage = "call"))
    expect_silent(plot(v, hue = "blue", stage = "measured"))
    graphics::par(op)
    grDevices::dev.off()
    expect_gt(file.size(f), 0)

    expect_error(plot(v, stage = "nonsense"), "holds no stage")
    expect_error(plot(v, zoom = 99), "between 1 and 4")
    expect_error(plot(v, mark = "nope"), "does not place")
})

test_that("the caller can name the panels, and the names are recycled", {
    Y <- make_plate()
    r <- call_reactivity(Y, controls = 11:30)
    l <- probe_layout(colnames(Y), block = rep(1:4, each = 16),
                      row = rep(rep(1:4, each = 4), 4), column = rep(1:4, 16))
    v <- plate_view(r, l, serum = "s1", measured = Y)

    # The headings are drawn with mtext, so that is where they are read
    # back from. Nothing else in the figure is asserted here.
    said <- character(0)
    testthat::local_mocked_bindings(
        mtext = function(text, ...) {
            said <<- c(said, as.character(text))
            invisible(NULL)
        }, .package = "graphics")

    f <- tempfile(fileext = ".png")
    grDevices::png(f, 900, 300)
    on.exit(grDevices::dev.off(), add = TRUE)

    said <- character(0)
    plot(v, stage = "centred")
    expect_true("After centring the serum" %in% said)

    said <- character(0)
    plot(v, stage = "centred", title = "a referência da coorte",
         sub = "bloco 1")
    expect_true("a referência da coorte" %in% said)
    expect_true("bloco 1" %in% said)
    expect_false("After centring the serum" %in% said)

    # One name per panel, in order, and a single name covers them all.
    said <- character(0)
    plot(v, stage = c("measured", "call"), title = c("um", "dois"), sub = "")
    expect_true(all(c("um", "dois") %in% said))
    expect_false("" %in% said)

    said <- character(0)
    plot(v, stage = c("measured", "call"), title = "só um")
    expect_equal(sum(said == "só um"), 2L)
})
