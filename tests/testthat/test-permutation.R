test_that("budget distinguishes a reachable p from a resolved tail", {
    b <- permutation_budget(10)
    expect_equal(b$tests, 20)
    expect_equal(b$minimum_B, 399)
    expect_equal(permutation_budget(10, 2)$minimum_B, 799)
    expect_equal(permutation_budget(125)$minimum_B, 4999)
    q <- .05 / (2 * b$tests)
    expect_lte(1 - q^(1/b$zero_hit_B), b$first_cutoff)
    expect_gt(1 - q^(1/(b$zero_hit_B - 1)), b$first_cutoff)
    expect_error(permutation_budget(0), "positive integer")
    expect_error(permutation_budget(2, 1.1), "positive integer")
    expect_error(permutation_budget(2, alpha = NA), "alpha")
    expect_error(permutation_budget(2, conf.level = 1), "conf.level")
    expect_error(permutation_budget(2, scores = 0), "positive integer")
    expect_error(permutation_budget(2, cohorts = 1.5), "positive integer")
    expect_error(permutation_budget(2, union = NA), "TRUE or FALSE")
})

test_that("the planned floors reproduce every published design", {
    # Each row is a design from the supplementary budget table, with the
    # hypotheses K, the bounded probabilities L and the width d it reports.
    plan <- function(...) permutation_budget(...)
    designs <- list(
        list(call = list(3, 2, union = TRUE),              K = 3,   L = 12,  d = 4,
             point = 59,    bound = 1479),
        list(call = list(3, 2),                            K = 12,  L = 12,  d = 1,
             point = 239,   bound = 1479),
        list(call = list(6, 2, union = TRUE),              K = 6,   L = 24,  d = 4,
             point = 119,   bound = 3293),
        list(call = list(10, 2, union = TRUE),             K = 10,  L = 40,  d = 4,
             point = 199,   bound = 5899),
        list(call = list(10, 2, scores = 8, union = TRUE), K = 10,  L = 160, d = 16,
             point = 199,   bound = 28041),
        list(call = list(12, 2, union = TRUE),             K = 12,  L = 48,  d = 4,
             point = 239,   bound = 7254),
        list(call = list(125, cohorts = 2),                K = 250, L = 500, d = 1,
             point = 4999,  bound = 49513),
        list(call = list(3, cohorts = 2),                  K = 6,   L = 12,  d = 1,
             point = 119,   bound = 738))
    for (u in designs) {
        b <- do.call(plan, u$call)
        expect_equal(b$hypotheses, u$K)
        expect_equal(b$tests, u$L)
        expect_equal(b$width, u$d)
        expect_equal(b$minimum_B, u$point)
        expect_equal(b$zero_hit_B, u$bound)
        # The reported floor is the smallest budget that works, not merely one
        # that works: one draw fewer must fail.
        q <- (1 - .95)/(2 * u$L)
        target <- .05/(u$d * u$K)
        expect_lte(1 - q^(1/b$zero_hit_B), target)
        expect_gt(1 - q^(1/(b$zero_hit_B - 1)), target)
    }
})

test_that("combining components into one hypothesis is free and widening is not", {
    # The width rises exactly as the family shrinks, so the resolved floor
    # depends on the component count alone.
    for (j in c(2L, 3L, 7L, 10L, 25L, 40L, 125L)) {
        fixed <- permutation_budget(j, 2L)
        joint <- permutation_budget(j, 2L, union = TRUE)
        expect_equal(fixed$width * fixed$hypotheses, joint$width * joint$hypotheses)
        expect_equal(fixed$zero_hit_B, joint$zero_hit_B)
        # Reaching the cutoff by a point value is cheaper for the smaller family.
        expect_lt(joint$minimum_B, fixed$minimum_B)
    }
    narrow <- permutation_budget(10, 2, union = TRUE)
    wide <- permutation_budget(10, 2, scores = 8, union = TRUE)
    expect_equal(wide$hypotheses, narrow$hypotheses)
    expect_gt(wide$zero_hit_B, 4 * narrow$zero_hit_B)
    # A conjunction leaves the hypotheses alone and doubles what must be bounded.
    single <- permutation_budget(125)
    both <- permutation_budget(125, cohorts = 2)
    expect_equal(both$hypotheses, single$hypotheses)
    expect_equal(both$tests, 2 * single$tests)
    expect_gt(both$zero_hit_B, single$zero_hit_B)
})

test_that("simultaneous bounds match exact binomial inversion including both endpoints", {
    x <- simulate_antibodyome()
    a <- blocked_test(x, list(one = "P1", two = c("P2","P3")), "group", B = 999)
    # Construct counts at the two endpoints and around a decision threshold.
    k <- c(0, 12, 999, 500)
    a$p_burden <- (k[1:2] + 1)/1000
    a$p_skat <- (k[3:4] + 1)/1000
    z <- permutation_diagnostics(a)
    exact <- vapply(k, function(i) as.numeric(binom.test(i, 999,
                       conf.level = 1 - .05/4)$conf.int), numeric(2))
    expect_equal(z$exceedances, k)
    expect_equal(z$lower, exact[1,])
    expect_equal(z$upper, exact[2,])
    expect_equal(z$holm_lower, p.adjust(exact[1,], "holm"))
    expect_equal(z$holm_upper, p.adjust(exact[2,], "holm"))
    expect_equal(z$reject, c(TRUE,TRUE,FALSE,FALSE))
    expect_equal(z$precision, c("below_or_at_alpha","unresolved",
                                "above_alpha","above_alpha"))
    expect_equal(z$delta_per_probe[1:2], a$delta / a$n_probes)
    expect_true(all(is.na(z$delta[3:4])))
})

test_that("unavailable contrasts remain in Holm without fictitious draws", {
    x <- simulate_antibodyome()
    sets <- list(one = "P1", absent = "absent")
    a <- blocked_test(x, sets, "group", B = 19)
    z <- permutation_diagnostics(a)
    expect_equal(z$holm, c(a$holm_burden, a$holm_skat))
    expect_equal(z$tests, rep(4,4))
    expect_false(any(z$reaches_first_cutoff))
    expect_true(all(is.na(z$exceedances[c(2,4)])))
    expect_true(all(is.na(z$holm_lower[c(2,4)])))
    expect_equal(z$precision[c(2,4)], rep("unsupported", 2))
    m <- blocked_test(x, sets, "group", strata = "group", B = 99)
    out <- permutation_diagnostics(m)
    expect_true(all(out$precision == "unsupported"))
    expect_true(all(out$p == 1 & !out$reject))
    expect_true(all(is.na(out$lower)))
})

test_that("paired diagnostics preserve both complete representations and adjust jointly", {
    x <- simulate_antibodyome()
    sets <- list(a = c("P1","P2"), b = "P3")
    a <- blocked_test(x, sets, "group", B = 99)
    b <- blocked_test(x, sets, "group", measure = "ranks", B = 199)
    z <- permutation_diagnostics(a,b[2:1, ])
    expect_equal(z$tests, rep(8,8))
    expect_equal(z$holm, p.adjust(c(a$p_burden,b$p_burden,a$p_skat,b$p_skat),"holm"))
    expect_equal(z$set, rep(c("a","b"),4))
    expect_equal(z$B, rep(c(99,99,199,199),2))
    expect_error(permutation_diagnostics(a[1, ]), "complete")
    expect_error(permutation_diagnostics(a,a), "matching")
    b$n_overlap[1] <- 10
    expect_error(permutation_diagnostics(a,b), "matching")
    a$p_skat[1] <- .0555
    expect_error(permutation_diagnostics(a), "grid")
    a$B[1] <- -1
    expect_error(permutation_diagnostics(a), "budget")
})

test_that("permutation audit does not change group orientation or the caller RNG", {
    x <- simulate_antibodyome(effect = 1)
    a <- blocked_test(x, list(A = paste0("P",1:4)), "group", B = 499, measure = "ranks")
    b <- blocked_test(x, list(A = paste0("P",1:4)), 1-x$metadata$group,
                      B = 499, measure = "ranks")
    set.seed(32)
    state <- .Random.seed
    d <- permutation_diagnostics(a)
    e <- permutation_diagnostics(b)
    expect_identical(state, .Random.seed)
    expect_equal(d$delta, -e$delta)
    expect_equal(d$exceedances, e$exceedances)
    expect_equal(d$holm, e$holm)
})
