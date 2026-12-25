#' A synthetic serum-by-probe experiment
#'
#' Simulated data for examples and vignettes. No participant contributed to
#' it and it reproduces no real study. The generating script is
#' `data-raw/example_cohort.R` in the package sources, which fixes the seed
#' and records it in `history`.
#'
#' @format An [antibodyome] object with 48 sera and 60 probes on the log
#'   scale. `metadata` has `sample_id`, `group` (24 cases coded 1 and 24
#'   controls coded 0) and `batch` (four batches of twelve, each balanced
#'   six against six, so every block is mixed). `annotation` maps the 60
#'   probes onto 40 antigens named `AG01` to `AG40`: the first twenty are
#'   printed twice, which is what makes the mapping many-to-one.
#' @details The planted signal is a difference in the rate of strong
#'   reactivity, not a uniform shift in intensity. A shift of plausible size
#'   stays under the three-deviation threshold and would leave the calls
#'   untouched, so a dataset built that way could not illustrate a blocked
#'   test of calls at all. Reactivity belongs to the antigen, so a planted
#'   reaction hits every probe printed for it, with independent measurement
#'   noise on each.
#'
#'   Cases react to `AG01`-`AG08` with probability 0.50 and controls with
#'   0.10, so the probe contrasts share a direction and burden summarises
#'   them well. For `AG09`-`AG12` the same holds, while for `AG13`-`AG16`
#'   the rates are reversed, so across that panel the contrasts cancel and
#'   only the variance component sees it. Every other antigen, including all
#'   of `AG17`-`AG26`, carries probability 0.12 in both groups. The secretory
#'   antigens also carry a small shared mean shift, so the two
#'   representations do not tell exactly the same story.
#'
#'   `AG17`-`AG26` have no planted difference in reactivity rate, yet they
#'   separate the groups in the relative-intensity representation. This is
#'   not an error in the data. Centring each serum on its own median makes
#'   the relative position of any panel depend on reactivity elsewhere on
#'   the array, and cases here react more often to a quarter of the
#'   antigens. The same mechanism is why a frequent response can vanish from
#'   an outlier count. Treat it as the dataset's main lesson rather than as
#'   a defect, and see `vignette("relative-intensity", package =
#'   "antibodyome")`.
#' @seealso [antibodyome_panels] for antigen sets matching this annotation,
#'   and [simulate_antibodyome()] for a generator without annotation
#'   structure.
#' @examples
#' summary(antibodyome_example)
#' table(antibodyome_example$metadata$batch, antibodyome_example$metadata$group)
"antibodyome_example"

#' Antigen sets for the synthetic experiment
#'
#' Prespecified antigen sets to use with [antibodyome_example]. Sets are
#' vectors of antigen symbols and are matched against the `symbol` column of
#' the annotation, so one set can cover several probes per antigen.
#'
#' @format A named list of five character vectors.
#'   \describe{
#'     \item{secretory}{`AG01`-`AG08`. Reactivity rates differ in one
#'       direction across the whole set.}
#'     \item{cytoskeletal}{`AG09`-`AG16`. Rates differ in opposite
#'       directions within the set, so they cancel in the total.}
#'     \item{nuclear}{`AG17`-`AG26`. No planted difference in rate.}
#'     \item{overlapping}{`AG05`-`AG12`. Shares antigens with both of the
#'       first two sets, so that overlap reporting has something to report.
#'       Overlapping sets are not independent hypotheses.}
#'     \item{absent}{`AG90`-`AG95`. None of these are on the array, so the
#'       set has no matched probes and the test abstains for it while it
#'       still occupies a place in the family.}
#'   }
#' @seealso [antibodyome_example], [antigen_sets()], [disjoint_partition()].
#' @examples
#' lengths(antibodyome_panels)
#' setdiff(antibodyome_panels$absent, antibodyome_example$annotation$symbol)
"antibodyome_panels"
