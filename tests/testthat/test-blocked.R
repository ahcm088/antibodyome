test_that("the fixed-budget null matches an enumerated blocked experiment", {
    # One case per block of three, always on the sole reactive serum.
    # Under the null X ~ Bin(2,1/3). Only X=2 is as extreme.
    set.seed(77)
    A <- matrix(rep(c(1,0,0), 2), ncol=1)
    ans <- block_scores(A, A[,1], rep(1:2,each=3), 19999)
    expect_equal(ans$n_overlap, 6)
    expect_equal(ans$delta, 1)
    expect_equal(ans$p_skat, ans$p_burden)
    expect_lt(abs(ans$p_burden - 1/9), .012)
})

test_that("ties are retained and no-overlap sets stay in the family", {
    y <- rep(0:1, each=4)
    Y <- matrix(seq_len(48),8, dimnames=list(NULL,letters[1:6]))
    sets <- list(a="a", absent="z")
    a <- blocked_test(Y,sets,y,strata=y,B=19)
    expect_equal(a$n_overlap, c(0,0))
    expect_true(all(is.na(a$delta)))
    expect_equal(a$p_burden,c(1,1))
    b <- blocked_test(Y,sets,y,threshold=50,B=19)
    expect_equal(b$p_skat,c(1,1))
    expect_equal(b$delta,c(0,NA_real_))
})

test_that("outside counts can remove all overlap, even within mixed strata", {
    Y <- matrix(rep(1:20,8),20,dimnames=list(NULL,letters[1:8]))
    Y[1:4,2] <- 200
    y <- seq_len(20)<=4
    a <- blocked_test(Y,list(a="a"),y,B=39)
    b <- blocked_test(Y,list(a="a"),y,condition="outside",B=39)
    expect_equal(a$n_overlap,20)
    expect_equal(b$n_overlap,0)
    expect_equal(b$holm_skat,1)
})

test_that("one family includes both scores and reversing groups changes the sign", {
    set.seed(22)
    Y <- matrix(rnorm(600),30,dimnames=list(NULL,letters[1:20]))
    Y[1:6,1:4] <- 12
    y <- seq_len(30) <= 15
    sets <- list(A=letters[1:4], B=letters[5:10])
    state <- .Random.seed
    a <- blocked_test(Y,sets,y,B=499)
    expect_identical(state,.Random.seed)
    b <- blocked_test(Y,sets,!y,B=499)
    expect_equal(a$delta,-b$delta)
    expect_equal(a$p_burden,b$p_burden)
    expect_equal(c(a$holm_burden,a$holm_skat),p.adjust(c(a$p_burden,a$p_skat),"holm"))
    expect_true(all(a$p_skat>=1/500))
    expect_error(blocked_test(Y,sets,y,B=0),"Invalid")
    expect_error(blocked_test(Y,sets,rep(TRUE,30)),"Both")
    Y[1,1] <- NA_real_
    expect_error(blocked_test(Y,sets,y),"finite")
})

test_that("conjunction matches sets and cannot switch tests between studies", {
    d <- data.frame(set=c("a","b"),condition="outside",n_probes=c(3L,5L),
                    measure="calls",threshold=3,family_size=2,target_key=c("a","b"),
                    delta=c(1,1),p_burden=c(.001,.002),p_skat=c(.8,.4))
    e <- d
    e$p_burden <- c(.9,.003)
    e$p_skat <- c(.001,.2)
    e$delta <- c(1,-1)
    x <- cohort_conjunction(d,e[2:1,])
    expect_equal(x$p_burden,c(.9,.003))
    expect_equal(x$p_skat,c(.8,.4))
    expect_equal(x$holm_burden,c(1,.012))
    expect_equal(x$concordant_burden,c(TRUE,FALSE))
    expect_error(cohort_conjunction(d,e[1,]),"families")
    e$condition <- "marginal"
    expect_error(cohort_conjunction(d,e),"conditions")
})

test_that("rank tests preserve ties and distinguish intensity from counts", {
    y <- rep(0:1,each=6)
    Y <- cbind(x=y, a=0, b=0)
    a <- blocked_test(Y,list(panel="x"),y,measure="ranks",B=199)
    expect_equal(a$delta,.5)
    expect_error(blocked_test(Y,list(panel="x"),y,measure="ranks",
                              condition="outside"),"marginal")
    expect_error(blocked_test(Y,list(panel="x"),y,measure="ranks",
                              threshold=3),"threshold")
    b <- blocked_test(Y,list(panel="x"),y,B=99)
    expect_error(cohort_conjunction(a,b),"measures")
})

test_that("cohorts must cover the entire family and the same targets", {
    Y <- matrix(seq_len(48),8,dimnames=list(NULL,letters[1:6]))
    S <- list(A=c("a","b"),B="c")
    f <- function(Z,sets=S) blocked_test(Z,sets,rep(0:1,4),B=19)
    a <- f(Y)
    b <- f(Y[,6:1])
    expect_equal(cohort_conjunction(a,b)$p_burden,a$p_burden)
    expect_error(cohort_conjunction(a[1,],b[1,]),"complete families")
    expect_error(cohort_conjunction(a,f(Y,list(A=c("a","e"),B="c"))),"symbols")
})
