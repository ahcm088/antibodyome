test_that("exact tails agree with a full grid for both measurements", {
    x <- simulate_antibodyome(n = 12, p = 20, seed = 41)
    sets <- list(one = paste0("P", 1:5), two = c("P1","P7"), absent = "none")
    b <- rep(1:3, 4)
    g <- c(0,1,1,0,1,1,1,1,1,0,0,1)
    all <- t(as.matrix(expand.grid(rep(list(0:1), 12))))
    keep <- colSums(abs(rowsum(all,b) - rowsum(matrix(g),b)[,1])) == 0
    V <- all[,keep] - stats::ave(g,b,FUN=mean)
    set.seed(87)
    before <- .Random.seed
    a <- test_panels(x, sets, g, b, method = "exact", measure = "both", threshold = .7)
    expect_identical(before, .Random.seed)
    expect_output(print(a), "exact enumeration")
    expect_null(a$seed)
    expect_true(all(a$results$tests == 12))
    expect_equal(a$results$holm, p.adjust(a$results$p, "holm"))
    for (m in c("calls","ranks")) {
        M <- blocked_measurements(x$intensities, m, .7)
        for (i in 1:2) {
            A <- M[,sets[[i]]]
            u <- crossprod(A,V)
            observed <- crossprod(A,g - stats::ave(g,b,FUN = mean))
            q <- rbind(colSums(u)^2, colSums(u^2))
            threshold <- c(sum(observed)^2, sum(observed^2))
            d <- subset(a$results, set == names(sets)[i] & measure == m)
            expect_equal(d$allocations, rep(ncol(V),2))
            expect_equal(d$tail_count, rowSums(q >= threshold - 1e-10))
            expect_equal(d$p, d$tail_count / ncol(V))
            expect_equal(d$min_p, rowMeans(q >= apply(q, 1, max) - 1e-10))
            expect_equal(d$precision, rep("exact",2))
        }
        expect_equal(a$tests[[m]]$delta, a$scores[[m]]$panels$delta)
    }
    miss <- subset(a$results, set == "absent")
    expect_true(all(miss$p == 1 & is.na(miss$tail_count) & is.na(miss$allocations)))
    expect_true(all(miss$precision == "unsupported"))
    expect_error(permutation_diagnostics(a$tests$ranks), "complete")
    expect_equal(cohort_conjunction(a$tests$ranks, a$tests$ranks)$p_burden,
                 a$tests$ranks$p_burden)
    # A34.1: enumeration has no sampling error, so each bound is the tail
    # itself and the pair of them is a point. An unsupported set has no tail at
    # all and carries NA for its count and its allocations, which is what first
    # broke the interval arithmetic.
    cj <- cohort_conjunction(a$tests$ranks, a$tests$ranks)
    gone <- a$tests$ranks$n_probes == 0L | a$tests$ranks$n_overlap == 0L
    expect_true(any(gone))
    for (s in c("burden", "skat")) {
        p <- cj[[paste0("p_", s)]]
        expect_equal(cj[[paste0("lower_", s)]][!gone], p[!gone])
        expect_equal(cj[[paste0("upper_", s)]][!gone], p[!gone])
        expect_equal(cj[[paste0("holm_lower_", s)]][!gone],
                     cj[[paste0("holm_", s)]][!gone])
        expect_equal(cj[[paste0("precision_", s)]][!gone],
                     rep("exact", sum(!gone)))
        expect_equal(cj[[paste0("precision_", s)]][gone],
                     rep("unsupported", sum(gone)))
        expect_true(all(is.na(cj[[paste0("upper_", s)]][gone])))
    }
})

test_that("two-sided ties determine the attainable p-value even with many allocations", {
    y <- cbind(A = 1:12, B = 0, C = 0)
    rownames(y) <- letters[1:12]
    x <- antibodyome(y, scale = "log")
    g <- rep(0:1, each = 6)
    s <- list(ordered = "A", constant = "B")
    fit <- test_panels(x, s, g, method = "exact", measure = "ranks", max_allocations = 924)
    d <- fit$results
    expect_equal(d$allocations, rep(924,4))
    expect_equal(d$tail_count, rep(c(2,924),2))
    expect_equal(d$min_p, d$p)
    expect_equal(d$reaches_first_cutoff, rep(c(TRUE,FALSE),2))
    expect_equal(d$reject, rep(c(TRUE,FALSE),2))
    other <- test_panels(x, s, 1-g, method = "exact", measure = "ranks")
    expect_equal(other$results$p, d$p)
    expect_equal(other$results$delta, -d$delta)
    expect_error(test_panels(x,s,g,method="exact",measure="ranks",max_allocations=923),
                 "ordered exceeds")
})

test_that("each outside panel retains its own allocation space and unsupported rows", {
    y <- matrix(rep(1:12,8),12,dimnames = list(LETTERS[1:12], letters[1:8]))
    y[1:4,2] <- 100
    x <- antibodyome(y, scale = "log")
    sets <- list(A = "a", B = "b")
    g <- 1:12 <= 4
    a <- test_panels(x, sets, g, condition = "outside", method = "exact")
    expect_equal(a$tests$calls$allocations, c(NA, choose(12,4)))
    expect_equal(a$tests$calls$n_overlap, c(0,12))
    expect_equal(a$tests$calls$p_skat, c(1,1/495))
    expect_equal(a$tests$calls$holm_skat, c(1,4/495))
    info <- a$support$calls$panels
    expect_equal(info$base_overlap, c(12,12))
    expect_equal(info$lost_cases, c(4,0))
    expect_equal(info$lost_controls, c(8,0))
    expect_equal(info$weight_retained, c(0,1))
    pure <- panel_support(x,sets,g,strata=g,condition="outside")$panels
    expect_true(all(is.na(pure$weight_retained)))
    expect_equal(pure$lost_controls, c(0,0))
    skew <- panel_support(x, sets, 1:12 %in% c(1,5,6,7,8,9),condition="outside")$panels
    expect_equal(skew$n_overlap, c(12,12))
    expect_equal(skew$weight_retained, c((3/4 + 15/8)/3,1))
    expect_error(test_panels(x, sets, g, condition = "outside", method = "exact",
                             max_allocations = 400), "B exceeds")
    z <- test_panels(x, sets, rep(0:1,6), condition = "outside", method = "exact")
    expect_equal(z$tests$calls$allocations, c(choose(4,2)*choose(8,4),924))
    mc <- blocked_test(x,sets,rep(0:1,6),condition="outside",B=99)
    expect_equal(cohort_conjunction(z$tests$calls,mc)$p_skat,
                 pmax(z$tests$calls$p_skat,mc$p_skat))
})

test_that("exact and Monte Carlo options cannot be silently mixed", {
    x <- simulate_antibodyome(n = 12, p = 20)
    f <- function(...) test_panels(x, list(one="P1"), "group", "batch", method = "exact", ...)
    expect_error(f(B=99), "Omit")
    expect_error(f(seed=1), "Omit")
    expect_error(f(conf.level=.95), "Omit")
    expect_error(f(alpha=0), "alpha")
    expect_error(f(max_allocations=1.2), "Invalid")
    expect_error(test_panels(x,list(one="P1"),"group",max_allocations=1), "requires")
    skip_if_not_installed("ggplot2")
    p <- plot(f())
    expect_equal(length(ggplot2::ggplot_build(p)$data), 2)
    expect_match(p$labels$subtitle, "Exact")
})
