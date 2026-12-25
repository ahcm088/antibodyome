test_that("the shipped experiment matches its documented structure", {
    x <- antibodyome_example
    expect_s3_class(x, "antibodyome")
    expect_identical(dim(x$intensities), c(48L, 60L))
    expect_false(anyNA(x$intensities))
    expect_identical(x$scale, "log")
    expect_identical(rownames(x$intensities), x$metadata$sample_id)
    expect_identical(colnames(x$intensities), x$annotation$probe_id)

    # Four batches of twelve, each balanced, so every block is mixed and
    # contributes to a blocked test.
    design <- with(x$metadata, table(batch, group))
    expect_identical(dim(design), c(4L, 2L))
    expect_true(all(design == 6L))

    # Forty antigens on sixty probes: twenty printed twice, twenty once.
    expect_identical(length(unique(x$annotation$symbol)), 40L)
    per_antigen <- table(x$annotation$symbol)
    expect_identical(as.integer(table(per_antigen)), c(20L, 20L))
    expect_identical(sort(unique(as.integer(per_antigen))), 1:2)

    # The generating script and its seed stay on the record, and the object
    # says in words that nobody contributed to it.
    expect_identical(x$history[[1]]$seed, 20261224L)
    expect_match(x$history[[1]]$script, "data-raw")
    expect_match(x$history[[1]]$note, "No participant")
})

test_that("the shipped panels exercise overlap and an absent target", {
    p <- antibodyome_panels
    expect_named(p, c("secretory", "cytoskeletal", "nuclear", "overlapping",
                      "absent"))
    expect_true(all(vapply(p, is.character, logical(1))))
    on_array <- antibodyome_example$annotation$symbol

    # Every set but the absent one is fully present on the array.
    present <- setdiff(names(p), "absent")
    for (nm in present)
        expect_true(all(p[[nm]] %in% on_array), info = nm)
    expect_false(any(p$absent %in% on_array))

    # The overlapping set shares antigens with both of the first two.
    expect_gt(length(intersect(p$overlapping, p$secretory)), 0L)
    expect_gt(length(intersect(p$overlapping, p$cytoskeletal)), 0L)
    # The first three sets are disjoint from one another.
    expect_length(intersect(p$secretory, p$cytoskeletal), 0L)
    expect_length(intersect(p$secretory, p$nuclear), 0L)
    expect_length(intersect(p$cytoskeletal, p$nuclear), 0L)
})

test_that("the planted signal reaches the representation it was built for", {
    x <- antibodyome_example
    fit <- test_panels(x, antibodyome_panels, group = "group",
                       strata = "batch", measure = "calls", B = 999)
    pick <- function(set, score)
        fit$results$reject[fit$results$set == set & fit$results$score == score]

    # The aligned set moves both scores; the cancelling set moves only the
    # variance component; the set with no planted difference moves neither.
    expect_true(pick("secretory", "burden"))
    expect_true(pick("secretory", "skat"))
    expect_false(pick("cytoskeletal", "burden"))
    expect_true(pick("cytoskeletal", "skat"))
    expect_false(pick("nuclear", "burden"))
    expect_false(pick("nuclear", "skat"))

    # The absent target abstains rather than returning a number, and stays
    # in the family while doing so.
    absent <- fit$results[fit$results$set == "absent", ]
    expect_true(all(absent$precision == "unsupported"))
    expect_true(all(absent$p == 1))
    expect_identical(unique(fit$results$tests), 10L)
})
