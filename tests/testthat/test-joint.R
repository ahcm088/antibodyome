test_that("joint enumeration is invariant to sample order, labels and panels", {
    x <- simulate_antibodyome(n = 12, p = 20, seed = 41)
    b <- rep(1:3, c(4, 5, 3))
    g <- c(1,0,0,0, 1,1,1,0,0, 1,1,1)
    sets <- list(a = c("P1","P2","P3"), b = c("P2","P4"), c = "P10", empty = "missing")
    original <- test_panels_joint(x, sets, g, b)
    a <- original$results
    expect_output(print(original), "exact enumeration")
    expect_equal(a$allocations, c(40,40,40,NA))
    expect_equal(a$p[4], 1)
    expect_equal(a$n_overlap, rep(9,4))
    expect_identical(a$precision[4], "unsupported")
    expect_equal(a$holm, p.adjust(a$p, "holm"))
    idx <- 12:1
    flipped <- antibodyome(x$intensities[idx,], scale = "log")
    revfit <- test_panels_joint(flipped, rev(sets), 1-g[idx], b[idx])
    expect_equal(a$p, rev(revfit$results$p))
    expect_equal(a$holm, rev(revfit$results$holm))
    expect_error(test_panels_joint(x, sets, g, b, max_allocations = 39), "exceeds")
    expect_error(test_panels_joint(x, sets, g, b, seed = 1), "Omit")
    expect_error(test_panels_joint(x, sets, g, b, B = 9), "Omit")
    expect_error(test_panels_joint(x, sets, g, b, conf.level = .9), "Omit")
})

test_that("joint support and absent panels retain the planned family", {
    y <- cbind(A = 1:12, B = 0, C = 0, D = -(1:12), E = 0)
    rownames(y) <- letters[1:12]
    x <- antibodyome(y, scale = "log")
    g <- rep(0:1, each = 6)
    sets <- list(ordered = "A", constant = "B", absent = "notfound", opposite = c("A","D"))
    fit <- test_panels_joint(x, sets, g)
    d <- fit$results
    expect_equal(d$p, c(2/924, 1, 1, 2/924))
    expect_equal(d$holm[1], 8/924)
    expect_identical(d$status, c("available","no_variation","no_probes","available"))
    expect_identical(fit$support$ranks$panels$status[4], "constant_total")
    none <- test_panels_joint(x, sets, g, g)$results
    expect_true(all(none$p == 1 & none$holm == 1 & !none$reject))
    expect_equal(none$status[1], "no_overlap")
    mc <- test_panels_joint(x, sets, g, method = "monte_carlo", B = 1999)$results
    expect_true(all(mc$lower[2:3] == 1 & mc$upper[2:3] == 1))
    expect_identical(mc$precision[2:3], c("constant","unsupported"))
})

test_that("T4 uses one seeded family and restores the RNG", {
    x <- simulate_antibodyome(n = 24, p = 20, seed = 5)
    s <- list(large = paste0("P",1:8), small = "P2", other = "none")
    run <- function(sets, ...) test_panels_joint(x, sets, "group", "batch",
                                                 method = "monte_carlo", ...)
    set.seed(487)
    state <- .Random.seed
    a <- run(s, B = 1999, seed = 4)
    expect_identical(.Random.seed, state)
    expect_identical(a, run(s, B = 1999, seed = 4))
    expect_equal(a$results$p, rev(run(rev(s), B = 1999, seed = 4)$results$p))
    expect_output(print(a), "Unresolved")
    expect_true(all(a$results$holm_lower <= a$results$holm_upper))
    expect_equal(a$results$allocations[1], 2000)
    expect_equal(a$results$reject, a$results$holm <= .05)
    expect_warning(run(s, B = 10), "unreachable")
    expect_error(run(s, B = 0), "Invalid")
    expect_error(run(s, seed = -1), "Invalid")
    expect_error(run(s, max_allocations = 9), "exact")
    expect_error(run(s, conf.level = 1), "conf.level")
})

test_that("T4 preserves an inclusive tie crossing and never exceeds four minima", {
    z <- cbind(1:16 == 1, 1:16 %in% 2:5, 1:16 %in% 6:10, rep(FALSE,16))*1
    expect_equal(joint_union(z, FALSE), c(1,16,16,16,4))
    expect_equal(joint_union(rbind(z[1,], z), TRUE), c(1,16,16,16,1))
    expect_equal(joint_union(matrix(1, 16, 4), FALSE), rep(16,5))
    expect_error(joint_order(matrix(2^30,2,1), diag(2), list(D = 2^30,w = c(1,1))),
                 "precision")
    expect_error(joint_order(matrix(c(1,2^28),2,1), diag(2), list(D = 2,w = c(1,1))),
                 "precision")
    sizes <- c(31,37,41,43,47,53,59,61,67,71)
    b <- rep(seq_along(sizes), sizes)
    expect_error(joint_weights(as.numeric(!duplicated(b)), b), "precision")
})
