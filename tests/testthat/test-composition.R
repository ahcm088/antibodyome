example_calls <- function() {
    y <- rbind(s1 = c(1,1,0,0,0), s2 = c(0,1,1,0,0),
               s3 = c(0,1,0,1,0), s4 = c(1,0,0,1,0), s5 = c(0,0,0,1,0))
    colnames(y) <- LETTERS[1:5]
    y
}

test_that("sharing preserves target identities, zeros and group denominators", {
    y <- example_calls()
    g <- c(s3 = "b", s4 = "b", s2 = "a", s5 = "b", s1 = "a")
    d <- repertoire_composition(y, g)
    expect_equal(d$sizes, c(2,3))
    expect_equal(d$targets$pattern, c("11","11","10","01","00"))
    expect_equal(d$targets$only_in, c(NA,NA,"a","b",NA))
    expect_equal(d$targets$n_groups, c(2,2,1,1,0))
    expect_equal(d$prevalence["b","A"], 1/3)
    expect_equal(d$prevalence["a","B"], 1)
    expect_equal(summary(d)$mean_breadth, c(2,5/3))
    expect_equal(summary(d)$only_here, c(1,1))
    expect_equal(summary(d)$shared, c(2,2))
    expect_output(print(d), "absent in every group: 1")
    single <- repertoire_composition(y[1, , drop = FALSE])
    expect_true(is.na(summary(single)$only_here))
    expect_true(all(is.na(single$targets$only_in)))
    expect_equal(repertoire_accumulation(single)$expected, c(0,2))
    one <- repertoire_composition(y[, 1, drop = FALSE], g)
    expect_equal(one$targets$pattern, "11")
    three <- repertoire_composition(y, c("red", "blue", "green", "red", "blue"))
    expect_equal(three$targets$pattern, c("100","111","010","111","000"))
})

test_that("invalid inputs never silently recode missing data or reorder samples", {
    y <- example_calls()
    expect_error(repertoire_composition(y, c("a","b")), "group")
    expect_error(repertoire_composition(y, c(1:4,NA)), "group")
    expect_error(repertoire_composition(y, setNames(1:5, letters[1:5])), "match")
    expect_error(repertoire_composition(y, threshold = 2), "threshold")
    expect_error(repertoire_composition(y, unit = "symbol"), "experiment")
    expect_error(repertoire_composition(unname(y)), "sample_id")
    expect_error(repertoire_composition(y * 2), "binary")
    y[2,1] <- NA
    expect_error(repertoire_composition(y), "binary")
    expect_error(repertoire_composition(antibodyome(y, scale = "log")), "Incomplete")
    expect_error(repertoire_composition(simulate_antibodyome(), "missing"), "Unknown")
})

test_that("the reference stays fixed across groups and symbols use any probe", {
    x <- simulate_antibodyome(n = 24, p = 12)
    a <- x$annotation
    a$symbol[1:2] <- "one"
    x <- annotate_antigens(x, a)
    tab <- describe_repertoire(x, threshold = 1)
    by_probe <- repertoire_composition(x, "group", threshold = 1)
    d <- repertoire_composition(x, "group", "symbol", threshold = 1)
    expect_identical(d$reference, tab$reference)
    expect_equal(by_probe$samples$breadth, tab$samples$reactive)
    expect_equal(by_probe$targets$positive, tab$probes$reactive)
    expect_equal(d$targets$n_probes[1], 2)
    expect_equal(d$calls[, "one"], as.numeric(rowSums(by_probe$calls[,1:2]) > 0),
                 ignore_attr = TRUE)
    expect_equal(ncol(d$calls), 11)
    expect_equal(repertoire_composition(x, "batch", threshold = 1)$calls,
                 by_probe$calls)
})

test_that("exact accumulation matches enumeration including unequal sample sizes", {
    y <- example_calls()
    d <- repertoire_composition(y, c(1,1,2,2,2))
    expect_equal(repertoire_accumulation(d)$samples, rep(0:2, 2))
    full <- repertoire_accumulation(d, common = FALSE)
    expect_equal(full$expected, c(0,2,3,0,5/3,7/3,3))
    z <- repertoire_accumulation(repertoire_composition(y))
    brute <- vapply(1:5, function(k) mean(combn(5, k, function(i)
        sum(colSums(y[i,,drop = FALSE]) > 0))), numeric(1))
    expect_equal(z$expected, c(0,brute))
    expect_error(repertoire_accumulation(d, NA), "common")
    expect_true(all(repertoire_accumulation(repertoire_composition(y * 0))$expected == 0))
})

test_that("empty pairs have no similarity and remain in pair counts", {
    y <- example_calls()
    y[4:5, ] <- 0
    d <- repertoire_composition(y, c(1,1,2,2,2))
    j <- as.matrix(repertoire_distance(d))
    s <- as.matrix(repertoire_distance(d, "sorensen"))
    expect_equal(j[1,2], 2/3)
    expect_equal(s[1,2], 1/2)
    expect_equal(j[1,4], 1)
    expect_true(is.na(j[4,5]) && is.na(s[4,5]))
    expect_equal(rownames(j), rownames(y))
    h <- repertoire_heterogeneity(d)
    expect_equal(h$pairs, c(1,6,3))
    expect_equal(h$undefined, c(0,0,1))
    expect_equal(h$defined + h$undefined, h$pairs)
    expect_equal(h$mean[3], 1)
    expect_error(repertoire_ordination(d), "empty")
    one <- repertoire_heterogeneity(repertoire_composition(y[1,,drop=FALSE]))
    expect_equal(one$pairs, 0)
    expect_true(is.na(one$mean))
})

test_that("distances and accumulation agree with vegan on a binary panel", {
    skip_if_not_installed("vegan")
    y <- example_calls()[,1:4]
    d <- repertoire_composition(y)
    expect_equal(as.numeric(repertoire_distance(d)),
                 as.numeric(vegan::vegdist(y, method = "jaccard", binary = TRUE)))
    expect_equal(as.numeric(repertoire_distance(d, "sorensen")),
                 as.numeric(vegan::vegdist(y, method = "bray", binary = TRUE)))
    expect_equal(repertoire_accumulation(d)$expected[-1],
                 as.numeric(vegan::specaccum(y, method = "exact")$richness))
})

test_that("ordination keeps sample identity, positive mass and sign-invariant geometry", {
    y <- example_calls()
    d <- repertoire_composition(y)
    o <- repertoire_ordination(d)
    ref <- stats::cmdscale(repertoire_distance(d), k = 2, eig = TRUE)
    expect_equal(o$coordinates$sample_id, rownames(y))
    expect_equal(o$eigenvalues, ref$eig, tolerance = 1e-10)
    expect_equal(as.numeric(dist(o$coordinates[,3:4])), as.numeric(dist(ref$points)))
    expect_equal(o$negative_fraction, sum(abs(ref$eig[ref$eig < 0]))/sum(abs(ref$eig)))
    expect_error(repertoire_ordination(d, group = 1:5), "Define group")
    expect_error(repertoire_ordination(repertoire_composition(y * 0 + 1)), "indistinguishable")
    x <- simulate_antibodyome()
    p <- repertoire_ordination(x, "group")
    pc <- prcomp(x$intensities)
    expect_equal(p$fraction, (pc$sdev^2/sum(pc$sdev^2))[1:2])
    expect_equal(rownames(p$loadings), colnames(x$intensities))
    expect_equal(as.numeric(dist(p$coordinates[,3:4])), as.numeric(dist(pc$x[,1:2])))
    expect_error(repertoire_ordination(x, method = "sorensen"), "distance")
})

test_that("rank abundance tracks the identity of each probe and handles ties", {
    y <- example_calls()
    x <- antibodyome(y, scale = "linear")
    a <- rank_abundance(x, samples = "s2")
    expect_equal(a$probe_id, c("B","C","A","D","E"))
    expect_equal(a$fraction, c(.5,.5,0,0,0))
    expect_equal(a$cumulative, c(.5,1,1,1,1))
    expect_error(rank_abundance(antibodyome(y * 0, scale = "linear")), "positive")
    expect_error(rank_abundance(simulate_antibodyome()), "linear")
})

test_that("composition figures build with ggplot2 and expose reusable data", {
    skip_if_not_installed("ggplot2")
    y <- example_calls()
    d <- repertoire_composition(y, c("a","a","b","b","b"))
    plots <- lapply(c("accumulation","rank","sharing","prevalence"),
                    function(k) plot(d, type = k))
    expect_equal(nrow(plots[[4]]$data), 8)
    expect_equal(sum(plots[[3]]$data$n), 4)
    plots <- c(plots, list(plot(repertoire_ordination(d)),
                           plot(rank_abundance(antibodyome(y, scale = "linear")))))
    for (p in plots) expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
    expect_error(plot(repertoire_composition(y * 0), "sharing"), "No observed")
})
