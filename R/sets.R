# --------------------------------------------------------------------------
# Antigen sets, and making them disjoint
# --------------------------------------------------------------------------
# A set-level test needs sets, and where they come from decides what the
# result means.
#
# Overlap is the trap. On a 1,534-antigen array the Gene Ontology yields
# about 2,576 usable sets whose sizes sum to 98,957, so each antigen sits in
# roughly 65 of them. A sweep over all of them can return 1,422 significant
# sets and still describe a handful of distinct findings, because the sets
# are mostly each other. No amount of multiplicity correction repairs this:
# Benjamini-Hochberg controls the false discovery rate over the family, not
# the redundancy within it. `disjoint_partition()` is the answer used here.
# It assigns every antigen to at most one set, so the significant sets can be
# counted.
#
# The partition is built without the outcome. That is enforced by the
# signature rather than asked of the user: `disjoint_partition()` has no
# argument for the group, so it cannot be tuned against it even by accident.
# Specific terms claim their antigens before generic ones, which is a choice
# about biology and not about the result: a small, precise term is the more
# informative owner of an antigen that several terms share.
# --------------------------------------------------------------------------


#' Antigen Sets from the Gene Ontology
#'
#' Maps the antigens on an array to Gene Ontology terms, keeping the terms
#' whose membership on this array falls within a size range.
#'
#' @param symbols Character vector of gene symbols, one per array column, in
#'   column order. Duplicates are allowed and are mapped once.
#' @param min_size,max_size Integer. Terms with fewer antigens than
#'   `min_size` or more than `max_size` present on the array are dropped.
#'   Defaults 10 and 200.
#' @param ontology Character vector of ontologies to keep, any of `"BP"`,
#'   `"MF"`, `"CC"`. Default `NULL` keeps all three.
#'
#' @details
#' Requires the Bioconductor packages `org.Hs.eg.db`, `GO.db` and
#' `AnnotationDbi`, which are suggested rather than required because the rest
#' of the package does not need them. Membership is taken through
#' `org.Hs.egGO2ALLEGS`, so a term includes the antigens of its descendants.
#'
#' The size range is not a tuning parameter dressed up as a default. Below
#' about ten antigens a set-level test has little to aggregate; above a
#' couple of hundred the term is too generic for its name to say what a
#' significant result means.
#'
#' @return A named list of character vectors of gene symbols, of class
#'   `antibodyome_sets`, carrying a `"terms"` attribute with the term names
#'   and ontologies.
#'
#' @examplesIf all(vapply(c("AnnotationDbi", "GO.db", "org.Hs.eg.db"), requireNamespace, logical(1), quietly = TRUE)) && !nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))
#' # Building the sets reads the whole GO-to-gene map, which takes about
#' # fifteen seconds and needs the three Bioconductor annotation packages.
#' # The guard above is the reason this is skipped during R CMD check, the
#' # same reason the matching tests carry skip_on_cran().
#' nuclear <- c("SNRPA", "SNRPB", "SNRPD1", "SNRPD2", "SNRPD3", "SNRPE",
#'              "SNRPF", "SNRPG", "TROVE2", "SSB", "TOP1", "CENPA", "CENPB",
#'              "PCNA", "FBL", "NCL", "NPM1", "HNRNPA1", "HNRNPC", "DDX5",
#'              "SRSF1", "SRSF2", "SF3B1", "PRPF8")
#' sets <- antigen_sets(nuclear, min_size = 5L, max_size = 40L)
#' sets
#'
#' # the redundancy is the reason disjoint_partition() exists: these two
#' # dozen antigens sit in well over a hundred overlapping terms
#' head(set_terms(sets), 3)
#' disjoint_partition(sets, nuclear, min_size = 5L)
#'
#' @seealso [disjoint_partition()]
#' @export
antigen_sets <- function(symbols, min_size = 10L, max_size = 200L,
                         ontology = NULL) {
    need <- c("AnnotationDbi", "GO.db", "org.Hs.eg.db")
    absent <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
    if (length(absent))
        stop("antigen_sets() needs the Bioconductor package(s) ",
             paste(absent, collapse = ", "),
             ". Install them, or build the sets yourself and pass them to ",
             "disjoint_partition() directly.", call. = FALSE)
    stopifnot(is.character(symbols), length(symbols) > 0L)
    min_size <- as.integer(min_size); max_size <- as.integer(max_size)
    if (min_size < 1L || max_size < min_size)
        stop("need 1 <= min_size <= max_size.")

    sym <- unique(symbols)
    # AnnotationDbi raises its own key error when nothing matches, which says
    # nothing useful about this package's argument. Say it here instead.
    map <- tryCatch(
        suppressMessages(AnnotationDbi::select(
            org.Hs.eg.db::org.Hs.eg.db, keys = sym, columns = "ENTREZID",
            keytype = "SYMBOL")),
        error = function(e)
            stop("none of `symbols` is a known gene symbol; are these gene ",
                 "symbols? The annotation reported: ", conditionMessage(e),
                 call. = FALSE))
    map <- map[!is.na(map$ENTREZID), , drop = FALSE]
    if (!nrow(map))
        stop("none of `symbols` mapped to an Entrez id; are these gene symbols?",
             call. = FALSE)
    eg2sym <- split(map$SYMBOL, map$ENTREZID)

    go2eg <- AnnotationDbi::as.list(org.Hs.eg.db::org.Hs.egGO2ALLEGS)
    sets <- lapply(go2eg, function(eg)
        unique(unlist(eg2sym[intersect(unique(eg), names(eg2sym))],
                      use.names = FALSE)))
    n <- lengths(sets)
    sets <- sets[n >= min_size & n <= max_size]
    if (!length(sets))
        stop("no GO term has between ", min_size, " and ", max_size,
             " of these antigens.")

    info <- suppressMessages(AnnotationDbi::select(
        GO.db::GO.db, keys = names(sets), columns = c("TERM", "ONTOLOGY"),
        keytype = "GOID"))
    info <- info[!duplicated(info$GOID), , drop = FALSE]
    info <- info[match(names(sets), info$GOID), , drop = FALSE]
    if (!is.null(ontology)) {
        ontology <- match.arg(ontology, c("BP", "MF", "CC"), several.ok = TRUE)
        keep <- info$ONTOLOGY %in% ontology
        sets <- sets[keep]; info <- info[keep, , drop = FALSE]
        if (!length(sets)) stop("no term left after the ontology filter.")
    }
    structure(sets, terms = info, class = c("antibodyome_sets", "list"))
}


#' A Disjoint Partition of the Antigens
#'
#' Assigns each antigen to at most one set, so that significant sets can be
#' counted rather than merely listed. Specific terms claim their antigens
#' before generic ones.
#'
#' @param sets A named list of character vectors, such as [antigen_sets()]
#'   returns.
#' @param symbols Character vector of the gene symbols present on the array.
#'   Only antigens on the array are assigned.
#' @param min_size Integer. A set enters the partition only if at least this
#'   many of its antigens are still unclaimed when its turn comes. Default 10.
#'
#' @details
#' Sets are visited in ascending order of how many of their antigens are on
#' the array, ties broken by set name, so the order is deterministic and does
#' not depend on how `sets` happened to be sorted. Each set takes the
#' antigens no earlier set has taken, and is kept only if `min_size` of them
#' remain. The returned list is in visit order, most specific first, which is
#' also the order the validation behind this package used.
#'
#' **This function never sees the outcome.** There is deliberately no
#' argument for the group, so the partition cannot be selected against the
#' result, including by a user who means well. Build it once, then test on it.
#'
#' Expect a large reduction: 2,576 Gene Ontology sets over a 1,534-antigen
#' array collapse to about 125 disjoint ones. That is the point. The sets
#' lost were the redundant ones.
#'
#' @return A named list of character vectors, of class
#'   `antibodyome_sets`, carrying the `"terms"` attribute of `sets` where it
#'   was present, subset to the sets kept.
#'
#' @examples
#' sets <- list(small = c("A", "B", "C"), big = c("A", "B", "C", "D", "E"))
#' # with min_size 3 only the specific term survives; it claims A, B, C first
#' disjoint_partition(sets, symbols = LETTERS[1:5], min_size = 3)
#'
#' @seealso [antigen_sets()] for where the sets come from, [kernel_test()]
#'   for what to do with the partition.
#' @export
disjoint_partition <- function(sets, symbols, min_size = 10L) {
    if (!is.list(sets) || !length(sets)) stop("`sets` must be a non-empty list.")
    if (is.null(names(sets)) || anyDuplicated(names(sets)))
        stop("`sets` must have unique names.")
    stopifnot(is.character(symbols))
    min_size <- as.integer(min_size)
    if (is.na(min_size) || min_size < 1L) stop("`min_size` must be >= 1.")

    present <- lapply(sets, function(s) unique(symbols[symbols %in% s]))
    ord <- order(lengths(present), names(sets))
    assigned <- character(0)
    out <- list()
    kept <- integer(0)
    for (i in ord) {
        free <- setdiff(present[[i]], assigned)
        if (length(free) < min_size) next
        out[[names(sets)[i]]] <- free
        kept <- c(kept, i)
        assigned <- c(assigned, free)
    }
    info <- attr(sets, "terms")
    structure(out,
              terms = if (!is.null(info)) info[kept, , drop = FALSE] else NULL,
              class = c("antibodyome_sets", "list"))
}

#' @export
print.antibodyome_sets <- function(x, ...) {
    n <- lengths(x)
    cat(sprintf("<antibodyome sets> %d sets, %d antigen memberships\n",
                length(x), sum(n)))
    if (length(x)) {
        u <- length(unique(unlist(x, use.names = FALSE)))
        cat(sprintf("  sizes: min %d, median %.0f, max %d\n",
                    min(n), stats::median(n), max(n)))
        cat(sprintf("  %d distinct antigens, each in %.1f sets on average\n",
                    u, sum(n) / u))
        if (isTRUE(all.equal(sum(n), u)))
            cat("  disjoint: every antigen is in exactly one set\n")
    }
    invisible(x)
}

#' Term Names of a Set Collection
#'
#' @param x An `antibodyome_sets` object.
#' @return A data frame with the set ids and, where [antigen_sets()] supplied
#'   them, the term names and ontologies. `NULL` if the collection carries no
#'   annotation.
#' @details
#' Sets built by hand carry no annotation, so this returns `NULL` for them.
#' That is the normal case for a prespecified panel: the name of the panel is
#' the whole description. The annotation exists for partitions derived from
#' the Gene Ontology, where a set id such as `GO:0000245` says nothing on its
#' own and the term name is needed to report the result.
#' @examples
#' # a collection built by hand carries no terms
#' plain <- disjoint_partition(list(small = LETTERS[1:4], big = LETTERS[1:8]),
#'                             symbols = LETTERS[1:8], min_size = 3)
#' set_terms(plain)
#'
#' # one that came annotated keeps the annotation of the sets it kept
#' annotated <- structure(
#'     list(small = LETTERS[1:4], big = LETTERS[1:8]),
#'     terms = data.frame(GOID = c("small", "big"),
#'                        TERM = c("a specific term", "a generic term"),
#'                        ONTOLOGY = c("BP", "BP")),
#'     class = c("antibodyome_sets", "list"))
#' set_terms(disjoint_partition(annotated, LETTERS[1:8], min_size = 3))
#'
#' @seealso [antigen_sets()], [disjoint_partition()].
#' @export
set_terms <- function(x) {
    stopifnot(inherits(x, "antibodyome_sets"))
    attr(x, "terms")
}
