# --------------------------------------------------------------------------
# coordination()
# --------------------------------------------------------------------------
# This gate licenses fitting a latent model, so the expensive error is a
# false positive. Three constructions pin it down: nothing shared, which must
# come back near one; a coordinated block, which must open it; and an array
# carrying nothing but a global reactivity level, which must NOT, because a
# factor fitted to that would be the serum's breadth wearing a biological
# name.
#
# Two defects are fixed here by tests rather than by comment, because both
# were live in the analysis this package came from. The annotation null runs
# backwards, and adjusting on a total that contains the set itself opens the
# gate on noise.
# --------------------------------------------------------------------------

sets9 <- split(paste0("ag", 1:90), rep(1:9, each = 10))

# calls built directly, so the structure is exactly what the test says
mkcalls <- function(n = 200, p = 90, base = 0.15, hot_sets = 0,
                    hot_frac = 0.3, hot_rate = 0.7, global = FALSE, seed = 1) {
    set.seed(seed)
    prob <- matrix(base, n, p)
    if (global)
        prob <- prob * matrix(rep(stats::runif(n, 0.2, 3), p), n, p)
    if (hot_sets > 0) {
        hot <- stats::rbinom(n, 1, hot_frac) == 1
        prob[hot, seq_len(hot_sets * 10)] <- hot_rate
    }
    prob[prob > 1] <- 1
    matrix(stats::rbinom(n * p, 1, prob), n, p,
           dimnames = list(paste0("s", seq_len(n)), paste0("ag", seq_len(p))))
}

gate_of <- function(M, ...) suppressMessages(
    coordination(M, sets9, reference = rep(TRUE, nrow(M)), n_null = 200,
                 seed = 3, ...))


# --- what the gate has to get right ---------------------------------------

test_that("nothing shared leaves the gate shut", {
    co <- gate_of(mkcalls())
    expect_s3_class(co, "antibodyome_coordination")
    expect_lt(co$ratio, 1.1)
    expect_false(co$passes_gate)
    expect_equal(co$n_sets, 9L)
    expect_equal(co$n_sera, 200L)
    expect_true(isTRUE(co$adjusted))
    expect_equal(co$null_type, "sera")
})

test_that("a coordinated block opens the gate", {
    expect_gt(gate_of(mkcalls(hot_sets = 3))$ratio, 1.5)
    expect_gt(gate_of(mkcalls(hot_sets = 6))$ratio, 1.5)
    expect_true(gate_of(mkcalls(hot_sets = 3))$passes_gate)
})

test_that("a global reactivity level alone does NOT open the gate", {
    # the trap the gate exists to avoid: every set's count carries the
    # serum's total, so without the adjustment this looks like structure
    M <- mkcalls(global = TRUE)
    expect_lt(gate_of(M)$ratio, 1.2)
    expect_false(gate_of(M)$passes_gate)
    expect_gt(gate_of(M, adjust = FALSE)$ratio, 3)

    # coordination of every set at once is a breadth axis, not set structure
    expect_lt(gate_of(mkcalls(hot_sets = 9))$ratio, 1.2)
})

test_that("the adjustment leaves the set out of its own nuisance", {
    # regressing on the whole-array total, the set included, forces the
    # residuals to sum near a constant and correlates them by construction;
    # on an array with nothing shared that inflated the ratio to 2.13
    M <- mkcalls()
    X <- vapply(sets9, function(s) rowSums(M[, s, drop = FALSE]),
                numeric(nrow(M)))
    tot <- rowSums(M)
    whole <- qr.resid(qr(cbind(1, log(tot + 1))), X)
    left_out <- vapply(seq_len(ncol(X)), function(j)
        qr.resid(qr(cbind(1, log(tot - X[, j] + 1))), X[, j]),
        numeric(nrow(X)))
    mean_r <- function(A) {
        C <- abs(stats::cor(A))
        mean(C[upper.tri(C)])
    }
    expect_gt(mean_r(whole), mean_r(left_out))
    expect_lt(gate_of(M)$ratio, 1.1)
})

test_that("the annotation null runs backwards and says so", {
    # kept only for reproducing earlier work: it redistributes coordination
    # between sets instead of destroying it, so more structure means a lower
    # ratio. Asserted so that nobody makes it the default again.
    M <- mkcalls(hot_sets = 3)
    expect_warning(coordination(M, sets9, reference = rep(TRUE, 200),
                                null = "annotation", adjust = FALSE,
                                n_null = 100, seed = 3),
                   "redistributes coordination")
    backwards <- suppressWarnings(
        coordination(M, sets9, reference = rep(TRUE, 200), null = "annotation",
                     adjust = FALSE, n_null = 200, seed = 3))
    forwards <- gate_of(M, adjust = FALSE)
    expect_lt(backwards$ratio, 1)
    expect_gt(forwards$ratio, 1.5)

    out <- paste(utils::capture.output(print(backwards)), collapse = " ")
    expect_match(out, "runs backwards")
})


# --- the reference sera ---------------------------------------------------

test_that("the controls are used by default and can be overridden", {
    set.seed(5)
    Y <- matrix(stats::rnorm(80 * 90), 80, 90,
                dimnames = list(paste0("s", 1:80), paste0("ag", 1:90)))
    r <- call_reactivity(Y, controls = 41:80)
    a <- coordination(r, sets9, n_null = 50, seed = 1)
    b <- coordination(r, sets9, reference = 41:80, n_null = 50, seed = 1)
    expect_equal(a$observed, b$observed)
    expect_equal(a$n_sera, 40L)
    expect_equal(coordination(r, sets9, reference = rep(TRUE, 80),
                              n_null = 50, seed = 1)$n_sera, 80L)
})

test_that("a bare calls matrix says it does not know the controls", {
    M <- mkcalls(n = 60)
    expect_message(coordination(M, sets9, n_null = 20, seed = 1),
                   "no controls recorded")
    expect_silent(coordination(M, sets9, reference = 1:40, n_null = 20,
                               seed = 1))
})

test_that("too few reference sera is refused rather than estimated", {
    expect_error(coordination(mkcalls(), sets9, reference = 1:4),
                 "at least 5")
})


# --- reproducibility and arguments ----------------------------------------

test_that("the same seed reproduces the null", {
    M <- mkcalls()
    a <- gate_of(M)
    b <- gate_of(M)
    d <- suppressMessages(coordination(M, sets9, reference = rep(TRUE, 200),
                                       n_null = 200, seed = 4))
    expect_identical(a$null, b$null)
    expect_false(isTRUE(all.equal(a$null, d$null)))
    expect_identical(a$observed, d$observed)      # the statistic is not random
})

test_that("the gate is a declared line and can be moved on purpose", {
    M <- mkcalls(hot_sets = 3)
    a <- gate_of(M)
    b <- gate_of(M, gate = 99)
    expect_equal(a$ratio, b$ratio)
    expect_true(a$passes_gate)
    expect_false(b$passes_gate)
    expect_equal(b$gate, 99)
})

test_that("the arguments are checked", {
    M <- mkcalls()
    expect_error(coordination(M, sets9[1:2]), "at least three sets")
    expect_error(coordination(M, unname(sets9)), "unique names")
    expect_error(coordination(M, sets9, n_null = 0), "`n_null`")
    expect_error(coordination(M, sets9, gate = NA), "`gate`")
    expect_error(coordination(M, sets9, adjust = NA), "TRUE or FALSE")
    expect_error(coordination(M, sets9, symbols = letters), "length ncol")
    expect_error(coordination(M, list(x = "nope", y = "nada", z = "none")),
                 "fewer than three sets have any antigen")
})

test_that("an array nobody reacts to has nothing to correlate", {
    M <- mkcalls()
    M[, ] <- 0L
    expect_error(coordination(M, sets9, reference = rep(TRUE, 200),
                              n_null = 10),
                 "nothing to correlate")
})


# --- printing -------------------------------------------------------------

test_that("the print method states the verdict, not just the number", {
    out <- paste(utils::capture.output(print(gate_of(mkcalls()))),
                 collapse = " ")
    expect_match(out, "9 sets over 200 reference sera")
    expect_match(out, "outside count adjusted")
    expect_match(out, "below heuristic threshold")

    out2 <- paste(utils::capture.output(print(gate_of(mkcalls(hot_sets = 3)))),
                  collapse = " ")
    expect_match(out2, "above heuristic threshold")

    out3 <- paste(utils::capture.output(
        print(gate_of(mkcalls(), adjust = FALSE))), collapse = " ")
    expect_match(out3, "NOT adjusted")
    expect_match(out3, "unadjusted counts can share variation")
})
