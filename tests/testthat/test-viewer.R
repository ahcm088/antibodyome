make_viewer <- function(n = 20, p = 64, seed = 5) {
    set.seed(seed)
    Y <- matrix(stats::rnorm(n * p), n, p,
                dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
    Y[seq_len(n / 2), 1:4] <- Y[seq_len(n / 2), 1:4] + 6
    Y
}

test_that("length is not a type in the emitted JSON", {
    # One probe is still a list of probes. A viewer that indexes probes[0]
    # breaks silently if a one-element vector collapses to a scalar.
    expect_identical(json_array(1), "[1]")
    expect_identical(json_array("a"), "[\"a\"]")
    expect_identical(json_array(c(TRUE, NA)), "[true,null]")
    expect_identical(json_array(character(0)), "[]")
    expect_error(json_object(x = 1:3), "wrap a vector")
})

test_that("strings that could end the payload early are escaped", {
    expect_identical(json_string("a\"b"), "\"a\\\"b\"")
    expect_identical(json_string("a\\b"), "\"a\\\\b\"")
    expect_identical(json_string("a\nb"), "\"a\\nb\"")
    expect_identical(json_string("a\tb"), "\"a\\tb\"")
})

test_that("what JSON has no word for becomes null", {
    expect_identical(json_array(c(1, NA, Inf, -Inf, NaN)),
                     "[1,null,null,null,null]")
})

test_that("the payload parses and carries what the page indexes", {
    skip_if_not_installed("jsonlite")
    Y <- make_viewer()
    r <- call_reactivity(Y, controls = 11:20)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    d <- tempfile()
    view_plate(r, l, Y, groups = rep(c("a", "b"), each = 10), dir = d,
               browse = FALSE)
    js <- readLines(file.path(d, "plate-data.js"))
    txt <- sub(";$", "", sub("^window\\.PLATE = ", "", js[2]))
    D <- jsonlite::fromJSON(txt, simplifyVector = FALSE)

    expect_length(D$probes, ncol(Y))
    expect_length(D$sera, nrow(Y))
    expect_length(D$measured, nrow(Y) * ncol(Y))
    expect_length(D$references, 1L)
    ref <- D$references[[1]]
    expect_length(ref$location, ncol(Y))
    expect_length(ref$shift, nrow(Y))
    expect_length(ref$calls, nrow(Y) * ncol(Y))
    expect_identical(D$layout$width, l$grid$width)
    expect_false(D$layout$measured)
})

test_that("the calls the page shows are the package's own", {
    # The page is not allowed to apply the threshold. If this ever fails,
    # the payload and the test have parted company and the page is deciding.
    skip_if_not_installed("jsonlite")
    Y <- make_viewer()
    r <- call_reactivity(Y, controls = 11:20)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    d <- tempfile()
    view_plate(r, l, Y, dir = d, browse = FALSE)
    js <- readLines(file.path(d, "plate-data.js"))
    D <- jsonlite::fromJSON(sub(";$", "", sub("^window\\.PLATE = ", "", js[2])))
    j <- match(l$probes, colnames(Y))
    expect_identical(as.integer(D$references$calls[[1]]),
                     as.integer(t(r$calls[, j, drop = FALSE])))
    expect_equal(D$references$shift[[1]], unname(r$shift))
})

test_that("rounding the payload is declared, and big enough to matter", {
    # digits is a display choice. It is also the reason the page must not
    # decide: a value this far from the threshold would flip.
    skip_if_not_installed("jsonlite")
    Y <- make_viewer()
    r <- call_reactivity(Y, controls = 11:20)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    read_measured <- function(dg) {
        d <- tempfile()
        view_plate(r, l, Y, dir = d, browse = FALSE, digits = dg)
        js <- readLines(file.path(d, "plate-data.js"))
        jsonlite::fromJSON(sub(";$", "", sub("^window\\.PLATE = ", "", js[2])))$measured
    }
    coarse <- read_measured(4)
    fine <- read_measured(15)
    expect_gt(max(abs(coarse - fine)), 0)
    expect_lt(max(abs(coarse - fine)), 0.01)
    expect_error(view_plate(r, l, Y, digits = 2, browse = FALSE),
                 "between 3 and 17")
})

test_that("several references become the selector", {
    skip_if_not_installed("jsonlite")
    Y <- make_viewer()
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    refs <- list(controls = call_reactivity(Y, controls = 11:20),
                 everyone = call_reactivity(Y, controls = seq_len(nrow(Y))))
    d <- tempfile()
    view_plate(refs, l, Y, dir = d, browse = FALSE)
    js <- readLines(file.path(d, "plate-data.js"))
    D <- jsonlite::fromJSON(sub(";$", "", sub("^window\\.PLATE = ", "", js[2])))
    expect_identical(D$references$name, c("controls", "everyone"))
    expect_identical(D$references$n_controls, c(10L, 20L))
    # the references must differ, or the selector shows the same thing twice
    expect_false(identical(D$references$calls[[1]], D$references$calls[[2]]))
})

test_that("the page ships with the package and is copied beside the data", {
    Y <- make_viewer()
    r <- call_reactivity(Y, controls = 11:20)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    d <- tempfile()
    p <- view_plate(r, l, Y, dir = d, browse = FALSE)
    expect_true(file.exists(p))
    expect_setequal(basename(list.files(d)),
                    c("index.html", "plate-data.js", "viewer.css", "viewer.js"))
    # the rule the page keeps must be written where a reader of it will look
    expect_true(any(grepl("NEVER evaluates the threshold",
                          readLines(file.path(d, "viewer.js")))))
})

test_that("a mismatch is refused rather than drawn", {
    Y <- make_viewer()
    r <- call_reactivity(Y, controls = 11:20)
    l <- synthetic_layout(colnames(Y), block_size = c(8, 8))
    expect_error(view_plate("not reactivity", l, Y, browse = FALSE),
                 "call_reactivity")
    expect_error(view_plate(r, "not a layout", Y, browse = FALSE),
                 "probe_layout")
    expect_error(view_plate(r, l, Y[, 1:10], browse = FALSE),
                 "same names")
    expect_error(view_plate(r, l, Y, groups = "one", browse = FALSE),
                 "one label per serum")
    expect_error(view_plate(list(a = r, a = r), l, Y, browse = FALSE),
                 "distinct, nonempty names")
    other <- synthetic_layout(c(colnames(Y), "ghost"), block_size = c(8, 8))
    expect_error(view_plate(r, other, Y, browse = FALSE),
                 "probes the experiment does not have")
})
