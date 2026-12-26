flow_example <- function() {
    y <- matrix(sin(1:144),12,12,dimnames=list(paste0("S",1:12),paste0("P",1:12)))
    antibodyome(y,metadata=data.frame(sample_id=rownames(y),group=rep(0:1,6),
                 pair=rep(1:6,each=2),batch=rep(1:2,each=6)),scale="log")
}
flow_panels <- list(first=c("P1","P2"),missing="absent")
flow_test <- function(x=flow_example(),group="group",question="panel",...) {
    analyze_panels(x,flow_panels,group,question=question,exchangeable=TRUE,...)
}

test_that("the analysis requires an explicit family and design confirmation", {
    x <- flow_example()
    expect_error(analyze_panels(x,flow_panels,"group"),"Prespecify")
    expect_error(flow_test(question="comp"),"Prespecify")
    expect_error(flow_test(B=-2),"Invalid B")
    expect_error(flow_test(max_allocations=1.5),"max_allocations")
    expect_error(flow_test(batch=c(NA,2:12)),"Missing")
    expect_error(flow_test(group=rep(letters[1:2],6)),"complete")
    expect_error(flow_test(condition="outside"),"additional")
    z <- analyze_panels(x,flow_panels,"group",question="panel")
    expect_identical(z$reason,"exchangeability_unconfirmed")
    expect_null(z$results)
    expect_s3_class(z$qc,"antibodyome_qc")
    expect_output(print(z),"abstain")
})

test_that("the prespecified budget is used only above the enumeration limit", {
    x <- flow_example()
    for (q in c("panel","component")) {
        a <- flow_test(x,question=q,strata="pair",max_allocations=64,B=1)
        expect_identical(a$method,"exact")
        expect_equal(a$plan$allocations,64)
        expect_equal(a$plan$tests,if (q=="panel") 2 else 8)
        expect_true(all(a$results$decision[a$results$set=="missing"]=="unsupported"))
        expect_equal(a$results$holm,stats::p.adjust(a$results$p,"holm"))
        expect_output(print(a),"decision")
        expect_identical(flow_test(x,question=q,max_allocations=923)$reason,
                         "enumeration_limit_exceeded")
        min_B <- a$plan$tests*20-1
        expect_identical(flow_test(x,question=q,max_allocations=923,B=min_B-1)$reason,
                         "insufficient_budget")
        set.seed(29)
        old <- .Random.seed
        m <- flow_test(x,question=q,max_allocations=923,B=min_B)
        expect_identical(.Random.seed,old)
        expect_identical(m$method,"monte_carlo")
        expect_equal(m$plan$zero_hit_B,permutation_budget(2,2)$zero_hit_B)
        expect_output(print(m),"cannot resolve any rejection")
        expect_identical(m$results,flow_test(x,question=q,max_allocations=923,B=min_B)$results)
        expect_equal(m$results$holm,stats::p.adjust(m$results$p,"holm"))
    }
})

test_that("crossing strata and batch detects confounding without dropping sera", {
    g <- rep(c(0,1,1,0),3)
    s <- rep(c("a.b","a"),each=2,times=3)
    b <- rep(c("c","b.c"),6)
    expect_equal(flow_test(group=g,strata=s)$plan$n_overlap,12)
    expect_equal(flow_test(group=g,batch=b)$plan$n_overlap,12)
    z <- flow_test(group=g,strata=s,batch=b)
    expect_identical(z$reason,"no_overlap")
    expect_equal(nrow(z$qc$blocks),4)
    expect_null(z$fit)
    partial <- flow_test(batch=c(1:2,rep(3,10)))
    expect_equal(partial$plan$n_overlap,10)
    expect_equal(nrow(partial$qc$samples),12)
    expect_equal(partial$plan$allocations,252)
})

test_that("lack of input support returns a reason with no test", {
    x <- flow_example()
    expect_identical(flow_test(group=rep(0,12))$reason,"single_group")
    expect_identical(flow_test(group=factor(rep("case",12)))$reason,"single_group")
    expect_identical(flow_test(batch="group")$reason,"no_overlap")
    expect_identical(analyze_panels(x,list(missing="Q"),"group",question="panel",
                                    exchangeable=TRUE)$reason,"no_probes")
    expect_identical(flow_test(subset(x,samples=c("S1","S2")))$reason,"too_few_samples")
    y <- x$intensities
    expect_identical(flow_test(antibodyome(y),rep(0:1,6))$reason,"log_scale_required")
    y[,1] <- NA_real_
    expect_identical(flow_test(antibodyome(y,scale="log"),rep(0:1,6))$reason,
                     "incomplete_measurements")
    y[] <- 1
    expect_identical(flow_test(antibodyome(y,scale="log"),rep(0:1,6))$reason,
                     "no_positive_mad")
})

test_that("point and bound disagreements remain unresolved, fixed totals affect burden", {
    d <- data.frame(reject=c(TRUE,FALSE,TRUE,FALSE,FALSE,FALSE,FALSE),
                    precision=c("above_alpha","below_or_at_alpha","unresolved",
                                "above_alpha","above_alpha","above_alpha","unsupported"),
                    status=c(rep("variable_total",3),"constant_total","constant_total",
                             "no_variation","no_probes"),
                    score=c(rep("skat",3),"burden","skat","skat","skat"))
    expect_identical(analysis_decision(d,"monte_carlo"),
                     c(rep("unresolved",3),"constant","not_rejected","constant","unsupported"))
})

# The three propositions behind the criterion for retiring the experimental
# label, in logs/antibodyome_criterio_experimental.md. Each holds by reading
# the code; these tests exist so that breaking one is a failure and not a
# silent change of meaning in the help page.

test_that("P1: the composed decision never creates a rejection", {
    grid <- expand.grid(
        reject = c(TRUE, FALSE),
        precision = c("below_or_at_alpha", "above_alpha", "unresolved",
                      "unsupported"),
        status = c("variable_total", "constant_total", "no_variation",
                   "no_overlap", "no_probes"),
        score = c("burden", "skat"),
        stringsAsFactors = FALSE)

    for (method in c("exact", "monte_carlo")) {
        decision <- analysis_decision(grid, method)
        # the containment itself: every reported rejection was one already
        expect_true(all(grid$reject[decision == "reject"]))
        expect_false(any(decision == "reject" & !grid$reject))
        # and nothing outside the documented vocabulary comes out
        expect_true(all(decision %in% c("reject", "not_rejected", "unresolved",
                                        "constant", "unsupported")))
    }

    # without the score column the fixed-total case cannot be attributed to
    # burden, and the containment must still hold
    bare <- grid[setdiff(names(grid), "score")]
    expect_true(all(bare$reject[analysis_decision(bare, "monte_carlo") ==
                                "reject"]))
})

test_that("P2: below the floor no rejection can be reported as certified", {
    # A design with real signal, so that there is a point rejection to be
    # withheld. Checking this on data that does not reject would pass without
    # testing anything.
    x <- simulate_antibodyome(n = 20, p = 12, effect = 3, seed = 4)
    sets <- list(first = paste0("P", 1:4), missing = "absent")
    run <- function(B) analyze_panels(x, sets, "group", question = "panel",
                                      exchangeable = TRUE,
                                      max_allocations = 923, B = B)
    floor_B <- permutation_budget(length(sets), 2L)$zero_hit_B
    expect_identical(floor_B, 921)

    under <- run(199)
    expect_identical(under$method, "monte_carlo")
    expect_identical(under$plan$zero_hit_B, floor_B)
    expect_true(under$plan$B + 1 < floor_B)
    # the point decision does reject, and clears alpha after Holm
    expect_true(under$results$reject[1])
    expect_lt(under$results$holm[1], 0.05)
    # and is still withheld, because no upper bound can reach the cutoff
    expect_identical(under$results$precision[1], "unresolved")
    expect_false(any(under$results$decision == "reject"))

    # at the floor the same data are allowed to certify, which is what makes
    # the check above a statement about the budget and not about these data
    at <- run(floor_B)
    expect_identical(at$results$precision[1], "below_or_at_alpha")
    expect_identical(at$results$decision[1], "reject")
})

test_that("P3: the route cannot be steered by the labels", {
    x <- flow_example()
    base <- flow_test(x, max_allocations = 923, B = 999)
    block <- x$metadata$batch
    set.seed(11)
    for (i in 1:20) {
        g <- x$metadata$group
        # permute within blocks, which is the set of allocations the test uses
        for (b in unique(block)) {
            ix <- which(block == b)
            g[ix] <- sample(g[ix])
        }
        y <- x
        y$metadata$group <- g
        alt <- flow_test(y, max_allocations = 923, B = 999)
        expect_identical(alt$method, base$method)
        expect_identical(alt$reason, base$reason)
        expect_identical(alt$plan$allocations, base$plan$allocations)
        expect_identical(alt$plan$zero_hit_B, base$plan$zero_hit_B)
        expect_identical(alt$plan$n_overlap, base$plan$n_overlap)
    }
})

test_that("C4.2: the reported floor is the floor the joint question needs", {
    # flow.R computes the floor with two scores over the whole family, while the
    # panel question unites four components per panel in a family of panels. The
    # two coincide because the width rises exactly as the family falls, and that
    # identity is what lets one reported number serve both questions. Asserted
    # here through analyze_panels(), not through permutation_budget() alone,
    # because it is the reported number that a user plans against.
    y <- matrix(sin(1:280),14,20,dimnames=list(paste0("S",1:14),paste0("P",1:20)))
    x <- antibodyome(y,metadata=data.frame(sample_id=rownames(y),
                     group=rep(0:1,7),batch=rep(1:2,each=7)),scale="log")
    for (k in 2:8) {
        sets <- stats::setNames(lapply(seq_len(k),function(j) paste0("P",2*j-1:0)),
                                paste0("set",seq_len(k)))
        marginal <- permutation_budget(k,2L)
        joint <- permutation_budget(k,2L,union=TRUE)
        expect_identical(marginal$zero_hit_B,joint$zero_hit_B)
        expect_equal(marginal$width*marginal$hypotheses,
                     joint$width*joint$hypotheses)
        expect_identical(marginal$tests,joint$tests)
        for (q in c("panel","component")) {
            a <- analyze_panels(x,sets,"group",strata="batch",question=q,
                                exchangeable=TRUE,max_allocations=100L,B=99L)
            expect_identical(a$plan$question,q)
            expect_identical(a$plan$zero_hit_B,joint$zero_hit_B)
            expect_identical(a$plan$zero_hit_B,marginal$zero_hit_B)
        }
    }
})
