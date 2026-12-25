ids <- function(n) sprintf("p%03d", seq_len(n))

test_that("coordinate origins are normalised but spacing is kept", {
    # A platform may start rows at 2 and columns at 11; the drawing must not
    # inherit an arbitrary origin, and must keep the gaps between occupied
    # positions, which is how a printed parity survives.
    l <- probe_layout(ids(4), block = c(3, 3, 3, 3), row = c(2, 2, 4, 4),
                      column = c(11, 15, 11, 15))
    expect_identical(min(l$row), 1L)
    expect_identical(min(l$column), 1L)
    expect_identical(min(l$block), 1L)
    expect_identical(sort(unique(l$column)), c(1L, 5L))
    expect_identical(sort(unique(l$row)), c(1L, 3L))
})

test_that("two probes never share a drawing cell", {
    l <- probe_layout(ids(96), block = rep(1:6, each = 16),
                      row = rep(rep(1:4, each = 4), 6),
                      column = rep(1:4, 24))
    cell <- paste(l$grid$y, l$grid$x)
    expect_identical(anyDuplicated(cell), 0L)
})

test_that("a replicated probe widens the block and repeats its value", {
    one <- probe_layout(ids(4), block = 1, row = c(1, 1, 2, 2),
                        column = c(1, 3, 1, 3), replicate = 1)
    two <- probe_layout(ids(4), block = 1, row = c(1, 1, 2, 2),
                        column = c(1, 3, 1, 3), replicate = 2)
    expect_identical(two$grid$block_width, one$grid$block_width + 1L)
    g <- layout_grid(two, c(10, 20, 30, 40))
    # the printed pair carries one value, side by side
    expect_identical(g[1, 1], g[1, 2])
    expect_identical(g[1, 3], g[1, 4])
    expect_identical(as.numeric(g[1, c(1, 3)]), c(10, 20))
    # drawing the pair closes the gap a single-spot layout leaves between
    # columns of one parity, which is what the printed slide looks like
    expect_true(all(!is.na(g[1, ])))
    expect_true(is.na(layout_grid(one, c(10, 20, 30, 40))[1, 2]))
})

test_that("the inferred tiling recovers the ProtoArray slide", {
    # 48 blocks of 22 x 20 on a 1 x 3 slide is 4 across by 12 down; the
    # outline is the only evidence, since platform files omit the tiling.
    expect_identical(unname(infer_arrangement(48, 22, 20)), c(4L, 12L))
    # the answer must still be a factorisation of the block count
    a <- infer_arrangement(35, 10, 10)
    expect_identical(as.integer(prod(a)), 35L)
})

test_that("an illustrative layout says so and is deterministic", {
    a <- synthetic_layout(ids(40), block_size = c(5, 4))
    b <- synthetic_layout(ids(40), block_size = c(5, 4))
    expect_false(a$measured)
    expect_identical(a$grid, b$grid)
    expect_true(any(grepl("NOT measured", capture.output(print(a)))))
    expect_error(synthetic_layout(ids(40), block_size = c(5, 4), n_blocks = 1),
                 "at least 2")
})

test_that("malformed geometry is refused", {
    # one value for the whole array is the shorthand for a single block
    expect_identical(probe_layout(ids(3), block = 1, row = 1:3,
                                  column = 1)$n_blocks, 1L)
    # any other mismatch is a mistake, and is not recycled into silence
    expect_error(probe_layout(ids(3), block = c(1, 1), row = 1:3,
                              column = 1:3), "one per probe")
    expect_error(probe_layout(ids(3), block = c(1, 1, 1), row = c(1, 2, 2.5),
                              column = c(1, 1, 2)), "whole numbers")
    expect_error(probe_layout(c("a", "a"), block = c(1, 1), row = c(1, 2),
                              column = c(1, 1)), "unique")
    expect_error(probe_layout(ids(4), block = c(1, 2, 3, 4), row = 1:4,
                              column = 1:4, arrangement = c(1, 2)),
                 "at least the number of blocks")
})

# A platform file is the fiddliest input the package reads, and the real
# ones are hundreds of megabytes, so the parser is exercised on a small
# file written here with the same shape: preamble, markers, trailing junk.
write_soft <- function(path, rows, marker = TRUE) {
    head <- c("^PLATFORM = GPLTEST", "!Platform_title = test array")
    tab <- c("ID\tDatabase ID\tBlock\tRow\tColumn\tGB_ACC", rows)
    writeLines(c(head, if (marker) "!platform_table_begin", tab,
                 "!platform_table_end"), path)
    path
}

test_that("a platform table is read and matched on the best column", {
    f <- write_soft(tempfile(fileext = ".soft"), c(
        "1\tBC001\t1\t2\t11\tAAA1",
        "2\tBC002\t1\t2\t13\tAAA2",
        "3\tBC003\t2\t2\t11\tAAA3",
        "4\tBC004\t2\t2\t13\tAAA4"))
    l <- layout_from_gpl(f, probes = c("BC001", "BC003", "BC004"))
    expect_true(l$measured)
    expect_identical(l$probes, c("BC001", "BC003", "BC004"))
    expect_match(l$source, "Database ID")
    expect_match(l$source, "100.0%")
    # the other identifier column works just as well
    expect_identical(layout_from_gpl(f, probes = c("AAA2", "AAA4"))$probes,
                     c("AAA2", "AAA4"))
})

test_that("the table is found without the begin marker and junk is dropped", {
    rows <- c("1\tBC001\t1\t1\t1\tAAA1", "2\tBC002\t1\t1\t3\tAAA2")
    with_marker <- layout_from_gpl(write_soft(tempfile(), rows),
                                   probes = c("BC001", "BC002"))
    without <- layout_from_gpl(write_soft(tempfile(), rows, marker = FALSE),
                               probes = c("BC001", "BC002"))
    expect_identical(with_marker$grid, without$grid)
    # the end marker must not survive as a row of spots
    expect_identical(length(without$probes), 2L)
})

test_that("names let the layout speak the experiment's vocabulary", {
    # platforms are keyed by accession, experiments often by symbol
    f <- write_soft(tempfile(), c("1\tBC001\t1\t1\t1\tAAA1",
                                  "2\tBC002\t1\t1\t3\tAAA2"))
    l <- layout_from_gpl(f, probes = c(GENEA = "BC001", GENEB = "BC002"))
    expect_identical(l$probes, c("GENEA", "GENEB"))
})

test_that("a table without positions, or that matches too little, is refused", {
    f <- tempfile()
    writeLines(c("^PLATFORM = GPLX", "!platform_table_begin",
                 "ID\tDatabase ID", "1\tBC001", "!platform_table_end"), f)
    expect_error(layout_from_gpl(f, probes = "BC001"), "does not record spot")

    g <- write_soft(tempfile(), c("1\tBC001\t1\t1\t1\tAAA1",
                                  "2\tBC002\t1\t1\t3\tAAA2"))
    expect_error(layout_from_gpl(g, probes = c("BC001", "X", "Y", "Z")),
                 "only 25.0% of probes")
    expect_error(layout_from_gpl(g, probes = c("X", "Y")), "matches any probe")
    # a deliberate partial array is allowed once said out loud
    expect_identical(length(layout_from_gpl(g, probes = c("BC001", "X", "Y", "Z"),
                                            min_matched = 0.1)$probes), 1L)
})
