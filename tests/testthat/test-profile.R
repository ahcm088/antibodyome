test_that("profile statistics and exact tails agree with a direct matrix calculation", {
    x <- simulate_antibodyome(n = 12, p = 24, seed = 903)
    b <- rep(1:3, 4)
    g <- c(0,1,1, 0,1,1, 0,0,1, 1,1,1)
    sets <- list(small = paste0("P",1:5), wide = paste0("P",1:24))
    fit <- profile_test(x,sets,g,b,method="exact")
    expect_output(print(fit), "Within-panel")
    expect_equal(fit$panels$n_overlap, c(8,8))
    expect_equal(fit$panels$weight, c(1.5,1.5))
    labels <- t(as.matrix(expand.grid(rep(list(0:1),12))))
    same <- colSums(abs(rowsum(labels,b) - c(1,3,4))) == 0
    V <- cbind(g, labels[,same]) - stats::ave(g,b,FUN = mean)
    expect_equal(ncol(V),17L)
    for (key in names(sets)) {
        p <- length(sets[[key]])
        M <- x$intensities[,sets[[key]],drop=FALSE]
        Z <- M - rowMeans(M)
        Z <- apply(Z, 2, function(z) z - stats::ave(z,b,FUN=mean))
        Z[b==3,] <- 0
        S <- crossprod(Z)/6
        W <- .5 * (S + diag(sum(diag(S))/(p-1),p))
        U <- crossprod(Z, V)
        q <- rbind(colSums(U^2), colSums(U * solve(W,U)))
        d <- fit$results[fit$results$set == key,]
        expect_equal(d$statistic, unname(q[,1]))
        expect_equal(d$tail_count, rowSums(q[,-1] >= q[,1]*(1-1e-10)))
        expect_equal(d$p, d$tail_count/16)
        probe <- fit$probes[fit$probes$set == key,]
        expect_equal(probe$delta, as.numeric(crossprod(M,V[,1]))/1.5)
        expect_equal(probe$deviation, probe$delta - mean(probe$delta))
        expect_equal(fit$panels$rms_deviation[fit$panels$set==key],
                     sqrt(mean(probe$deviation^2)))
    }
    expect_equal(fit$results$holm, p.adjust(fit$results$p,"holm"))
    expect_equal(fit$panels$covariance_rank, c(4,6))
})

test_that("arbitrary serum offsets disappear from the profile including nonzero case levels", {
    x <- simulate_antibodyome(n = 12, p = 20, seed = 887)
    sets <- list(all = colnames(x$intensities))
    g <- x$metadata$group
    y <- x
    y$intensities <- x$intensities + 2*g
    z <- x
    z$intensities <- x$intensities + seq_len(12)^2
    run <- function(data) profile_test(data,sets,"group","batch",method="exact")
    d <- run(x)
    f <- run(y)
    h <- run(z)
    expect_equal(f$panels$mean_delta, d$panels$mean_delta + 2)
    expect_equal(f$probes$deviation, d$probes$deviation)
    expect_equal(h$probes$deviation, d$probes$deviation)
    expect_equal(h$results$p, d$results$p)
    expect_equal(f$results$p, d$results$p)
    expect_equal(f$results$statistic, d$results$statistic)
    rev <- profile_test(x, sets, 1-g, "batch", method="exact")
    expect_equal(rev$probes$deviation, -d$probes$deviation)
    expect_equal(rev$results$p, d$results$p)
    reordered <- run(subset(x, probes = rev(colnames(x$intensities))))
    expect_equal(reordered$results$p, d$results$p)
    expect_equal(reordered$results$statistic, d$results$statistic)
})

test_that("common-only panels, absent probes, ties and no overlap are explicit", {
    M <- outer(1:8, c(1,2,3,3,4), "+")
    dimnames(M) <- list(letters[1:8], LETTERS[1:5])
    x <- antibodyome(M,scale="log")
    sets <- list(panel=LETTERS[1:5],one="A",missing="Z")
    g <- rep(0:1,each=4)
    a <- profile_test(x,sets,g,method="exact")
    expect_equal(a$panels$status,c("constant_profile","too_few_probes","too_few_probes"))
    expect_equal(a$panels$mean_delta[1],4)
    expect_equal(a$results$tail_count[1:2], c(70,70))
    expect_true(all(a$results$p == 1))
    expect_true(all(is.na(a$results$statistic[3:6])))
    expect_equal(a$probes$deviation[1:5],rep(0,5))
    z <- profile_test(x,sets,g,g,B=499)
    expect_true(all(z$results$precision == "unsupported"))
    expect_true(all(is.na(z$results$tail_count)))
    expect_true(all(is.na(z$results$holm_upper)))
    expect_true(all(z$results$p == 1))
    expect_equal(z$panels$status[1], "no_overlap")
    expect_named(profile_test(x,sets[3],g,method="exact")$probes,
                 c("set","probe_id","symbol","delta","deviation"))
    x$intensities[5:8,1] <- x$intensities[5:8,1] + 1
    f <- profile_test(x, sets, g, method="exact")
    expect_equal(f$results$tail_count[1:2],c(2,2))
    expect_equal(f$results$holm[1:2],rep(12/70,2))
})

test_that("Monte Carlo uses uniform block allocations, fixed budget and joint bounds", {
    x <- simulate_antibodyome(n=12,p=20,seed=390)
    g <- c(1,1,1,0,0,0, 0,0,1,1,1,1)
    b <- rep(1:2,each=6)
    sets <- list(a=paste0("P",1:5), b=paste0("P",6:20))
    set.seed(17)
    state <- .Random.seed
    mc <- profile_test(x,sets,g,b,seed=15,B=9999)
    expect_identical(.Random.seed,state)
    exact <- profile_test(x,sets,g,b,method="exact")
    expect_lt(max(abs(mc$results$p - exact$results$p)), .025)
    expect_equal(mc$results$p,(1+mc$results$tail_count)/10000)
    # A simultaneous confidence interval can miss a true tail for any
    # given seed. Check the inversion itself against the binomial test.
    ref <- vapply(mc$results$tail_count, function(k)
        as.numeric(binom.test(k,9999,conf.level=1-.05/4)$conf.int), numeric(2))
    expect_equal(mc$results$lower, ref[1,])
    expect_equal(mc$results$upper, ref[2,])
    for (m in c("ridge","euclidean")) {
        f <- profile_test(x,sets,g,b,metric=m,seed=15,B=9999)
        expect_equal(f$results$p,mc$results$p[mc$results$metric == m])
        expect_equal(f$results$holm,p.adjust(f$results$p,"holm"))
    }
    expect_warning(profile_test(x,sets,g,b,B=9), "unreachable")
})

test_that("invalid designs and ambiguous method arguments fail before testing", {
    x <- simulate_antibodyome(n=12,p=20)
    f <- function(...) profile_test(x,list(a=c("P1","P2")),"group","batch",...)
    expect_error(f(method="exact",max_allocations=10),"exceeds")
    expect_error(f(method="exact",seed=0),"Omit")
    expect_error(f(B=0),"Invalid")
    expect_error(f(max_allocations=2),"exact")
    expect_error(f(conf.level=1),"conf.level")
    expect_error(profile_test(x,NULL,"group"),"named")
    expect_error(profile_test(x,list(a="P1"),"group",rep(NA,12)), "Missing")
    x$scale <- "linear"
    expect_error(f(), "log-scale")
    x$scale <- "log"
    x$intensities[1,1] <- NA
    expect_error(f(), "complete")
})

test_that("plots retain individual probes and use the mean as reference", {
    skip_if_not_installed("ggplot2")
    x <- simulate_antibodyome(n=12,p=20)
    d <- profile_test(x,list(a=paste0("P",1:4),b="absent"),"group","batch",method="exact")
    expect_error(plot(d),"Specify")
    expect_error(plot(d,set="b"),"Unavailable")
    p <- plot(d,set="a")
    layers <- ggplot2::ggplot_build(p)$data
    expect_equal(layers[[1]]$xintercept,d$panels$mean_delta[1])
    expect_equal(nrow(layers[[3]]), 4)
})
