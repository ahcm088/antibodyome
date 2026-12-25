test_that("the partition is disjoint, which is the whole point", {
    set.seed(2)
    syms <- paste0("g", 1:200)
    sets <- lapply(1:40, function(i) sample(syms, sample(12:60, 1)))
    names(sets) <- sprintf("SET:%04d", 1:40)
    dj <- disjoint_partition(sets, syms, min_size = 10)
    all_members <- unlist(dj, use.names = FALSE)
    expect_equal(anyDuplicated(all_members), 0L)
    expect_true(all(lengths(dj) >= 10))
    expect_true(all(all_members %in% syms))
})

test_that("specific terms claim their antigens before generic ones", {
    sets <- list(generic = LETTERS[1:10], specific = LETTERS[1:5])
    dj <- disjoint_partition(sets, LETTERS[1:10], min_size = 5)
    expect_setequal(dj$specific, LETTERS[1:5])
    expect_setequal(dj$generic, LETTERS[6:10])
})

test_that("a set that loses too many antigens is dropped, not shrunk", {
    sets <- list(first = LETTERS[1:6], second = LETTERS[1:8])
    dj <- disjoint_partition(sets, LETTERS[1:8], min_size = 5)
    expect_named(dj, "first")          # second has only 2 free, below 5
    expect_setequal(dj$first, LETTERS[1:6])
})

test_that("the order does not depend on how sets arrived", {
    set.seed(3)
    syms <- paste0("g", 1:150)
    sets <- lapply(1:30, function(i) sample(syms, sample(12:50, 1)))
    names(sets) <- sprintf("S%02d", 1:30)
    a <- disjoint_partition(sets, syms, min_size = 10)
    b <- disjoint_partition(sets[sample(30)], syms, min_size = 10)
    expect_equal(a[order(names(a))], b[order(names(b))])
})

test_that("the result is in visit order, most specific first", {
    # the order is not cosmetic: downstream permutation seeds are derived from
    # a set's position, so this is what reproduces the validated p-values
    set.seed(4)
    syms <- paste0("g", 1:120)
    sets <- lapply(1:20, function(i) sample(syms, sample(12:45, 1)))
    names(sets) <- sprintf("S%02d", 1:20)
    dj <- disjoint_partition(sets, syms, min_size = 10)
    # the order is by how many of a set's antigens are on the array, not by
    # how many it ends up keeping after earlier sets have claimed theirs
    present <- vapply(sets, function(s) length(unique(syms[syms %in% s])),
                      integer(1))
    expect_false(is.unsorted(present[names(dj)]))
})

test_that("only antigens on the array are assigned", {
    sets <- list(s = c("A", "B", "Z", "Y", "X"))
    dj <- disjoint_partition(sets, c("A", "B"), min_size = 2)
    expect_setequal(dj$s, c("A", "B"))
})

test_that("the partition cannot see the outcome", {
    # the guarantee is structural: there is no argument through which a group
    # could be passed, so the partition cannot be tuned against the result
    expect_false(any(c("group", "y", "outcome", "labels") %in%
                         names(formals(disjoint_partition))))
    expect_named(formals(disjoint_partition), c("sets", "symbols", "min_size"))
})

test_that("bad input is refused", {
    expect_error(disjoint_partition(list(), letters), "non-empty")
    expect_error(disjoint_partition(list(letters[1:3]), letters),
                 "unique names")
    expect_error(disjoint_partition(list(a = letters[1:3], a = letters[4:6]),
                                    letters), "unique names")
    expect_error(disjoint_partition(list(a = letters), letters, min_size = 0),
                 "min_size")
})

test_that("annotation follows the sets it belongs to", {
    sets <- structure(list(a = LETTERS[1:5], b = LETTERS[1:8]),
                      terms = data.frame(GOID = c("a", "b"),
                                         TERM = c("alpha", "beta"),
                                         ONTOLOGY = c("BP", "MF")),
                      class = c("antibodyome_sets", "list"))
    dj <- disjoint_partition(sets, LETTERS[1:8], min_size = 3)
    expect_equal(nrow(set_terms(dj)), length(dj))
    expect_equal(set_terms(dj)$GOID, names(dj))
})

test_that("print says whether the collection is disjoint", {
    sets <- list(a = LETTERS[1:5], b = LETTERS[1:8])
    expect_match(paste(utils::capture.output(
        print(structure(sets, class = c("antibodyome_sets", "list")))),
        collapse = " "), "each in 1\\.6 sets")
    dj <- disjoint_partition(sets, LETTERS[1:8], min_size = 3)
    expect_match(paste(utils::capture.output(print(dj)), collapse = " "),
                 "every antigen is in exactly one set")
})

test_that("antigen_sets refuses clearly when Bioconductor is absent", {
    skip_if(all(vapply(c("AnnotationDbi", "GO.db", "org.Hs.eg.db"),
                       requireNamespace, logical(1), quietly = TRUE)),
            "Bioconductor annotation present")
    expect_error(antigen_sets(c("TROVE2", "SSB")), "Bioconductor package")
})

# The test above only ever checks the refusal, so on a machine that has the
# annotation it certifies nothing. These cover the working path, which is
# where the redundancy the partition exists to remove actually appears.

spliceosomal_symbols <- function()
    c("SNRPA", "SNRPB", "SNRPD1", "SNRPD2", "SNRPD3", "SNRPE", "SNRPF",
      "SNRPG", "SNRPB2", "SNRPN", "TROVE2", "SSB", "RPLP0", "RPLP1",
      "RPLP2", "TOP1", "CENPA", "CENPB", "PCNA", "FBL", "NCL", "NPM1",
      "HNRNPA1", "HNRNPA2B1", "HNRNPC", "HNRNPK", "DDX5", "SRSF1",
      "SRSF2", "SF3B1", "U2AF1", "PRPF8", "EFTUD2", "SNU13", "LSM2",
      "LSM3", "LSM4", "LSM5", "LSM6", "LSM7", "LSM8", "DHX9", "XRN2")

test_that("antigen_sets builds sets that honour the size range", {
    skip_on_cran()
    skip_if_not_installed("AnnotationDbi")
    skip_if_not_installed("GO.db")
    skip_if_not_installed("org.Hs.eg.db")
    symbols <- spliceosomal_symbols()
    sets <- antigen_sets(symbols, min_size = 5L, max_size = 60L)

    expect_s3_class(sets, "antibodyome_sets")
    expect_true(length(sets) > 0L)
    expect_true(all(lengths(sets) >= 5L & lengths(sets) <= 60L))
    # membership is restricted to the array, never widened to the whole term
    expect_true(all(unlist(sets, use.names = FALSE) %in% symbols))
    expect_false(any(vapply(sets, anyDuplicated, integer(1)) > 0L))
    expect_true(all(grepl("^GO:[0-9]{7}$", names(sets))))

    terms <- set_terms(sets)
    expect_identical(names(terms), c("GOID", "TERM", "ONTOLOGY"))
    expect_identical(terms$GOID, names(sets))
    expect_false(anyNA(terms$TERM))
    expect_true(all(terms$ONTOLOGY %in% c("BP", "MF", "CC")))
})

test_that("the ontology filter keeps a subset and nothing else", {
    skip_on_cran()
    skip_if_not_installed("AnnotationDbi")
    skip_if_not_installed("GO.db")
    skip_if_not_installed("org.Hs.eg.db")
    symbols <- spliceosomal_symbols()
    all_sets <- antigen_sets(symbols, min_size = 5L, max_size = 60L)
    mf <- antigen_sets(symbols, min_size = 5L, max_size = 60L,
                       ontology = "MF")

    expect_true(all(names(mf) %in% names(all_sets)))
    expect_true(length(mf) < length(all_sets))
    expect_true(all(set_terms(mf)$ONTOLOGY == "MF"))
    expect_identical(mf[names(mf)], all_sets[names(mf)])
    expect_error(antigen_sets(symbols, ontology = "XX"), "arg")
})

test_that("the Gene Ontology is redundant and the partition says by how much", {
    skip_on_cran()
    skip_if_not_installed("AnnotationDbi")
    skip_if_not_installed("GO.db")
    skip_if_not_installed("org.Hs.eg.db")
    symbols <- spliceosomal_symbols()
    sets <- antigen_sets(symbols, min_size = 5L, max_size = 60L)
    partition <- disjoint_partition(sets, symbols, min_size = 5L)

    # the whole argument for partitioning, measured rather than asserted
    expect_true(length(partition) < length(sets) / 10)
    expect_identical(sum(lengths(partition)),
                     length(unique(unlist(partition, use.names = FALSE))))
    expect_true(all(unlist(partition, use.names = FALSE) %in% symbols))
    expect_equal(nrow(set_terms(partition)), length(partition))
    expect_identical(set_terms(partition)$GOID, names(partition))
})

test_that("antigen_sets rejects arguments that cannot describe a set", {
    skip_on_cran()
    skip_if_not_installed("AnnotationDbi")
    skip_if_not_installed("GO.db")
    skip_if_not_installed("org.Hs.eg.db")
    expect_error(antigen_sets(character(0)), "length")
    expect_error(antigen_sets(1:5), "is.character")
    expect_error(antigen_sets("SNRPB", min_size = 0L), "min_size")
    expect_error(antigen_sets("SNRPB", min_size = 10L, max_size = 5L),
                 "min_size")
    # the annotation's own key error must not leak through
    expect_error(antigen_sets(c("NOTAGENE1", "NOTAGENE2")),
                 "are these gene symbols")
})
