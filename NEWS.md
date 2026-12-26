# antibodyome 1.4.0

* `cohort_conjunction()` reports bounds. It was the one route in the
  package that returned a decision without saying whether the budget
  could support it: `blocked_test()` has `permutation_diagnostics()`,
  the joint test carries `precision` in its table, and
  `analyze_panels()` abstains outright, while the conjunction reported
  Holm-adjusted replications and said nothing about resolution. Each
  score now also carries `lower_*`, `upper_*`, `holm_lower_*`,
  `holm_upper_*` and `precision_*`, and the function takes `alpha` and
  `conf.level`.

  The bounds are honest about what a maximum costs. With \eqn{p_1} and
  \eqn{p_2} the two cohorts' tails and \eqn{[\ell_i, u_i]} endpoints
  holding simultaneously over every marginal tail in both cohorts, the
  coverage event gives \eqn{\ell_i \le p_i \le u_i} at once, and the
  maximum is monotone in each argument, so
  \eqn{\max(\ell_1, \ell_2)} and \eqn{\max(u_1, u_2)} bracket
  \eqn{\max(p_1, p_2)} at the same confidence. Taking a maximum costs no
  multiplicity, which is why `permutation_budget(n, cohorts = 2L)`
  reports width one for the two cohorts and charges only the
  set-by-score hypotheses. Holm then runs over exactly that family.

* Enumerated tails are reported as points, with `precision` `"exact"`
  when both cohorts enumerated, because a Clopper-Pearson interval on an
  enumerated count would manufacture uncertainty the design removed.
  Mixing an enumerated cohort with a sampled one is still allowed: a
  point is a valid interval. Sets without support keep `NA` bounds and
  `"unsupported"`.

* `cohort_conjunction()` now requires the budget its bounds need, `B`
  from `blocked_test()` or `allocations` from the enumerated route, and
  refuses a p-value that does not sit on that budget's grid of
  attainable tails. Rounding such a value to the nearest count would
  invent an observation and then report intervals around it that look
  like measurements.

# antibodyome 1.3.0

* `plot()` on a plate view takes `title` and `sub`, recycled over the
  stages it draws. A figure for a document is written in that document's
  language, and the panels of one figure often differ by something other
  than the stage: the same plate under two references, say. Until now the
  stage named every panel, in English, and a caller who wanted anything
  else had to draw over it.

# antibodyome 1.2.1

* The page `view_plate()` writes now works on a phone. It had never been
  opened on one. Four defects, none of which a test could have raised:
  the document had no viewport declaration, so it laid out at desktop
  width; the plate was sized from constants instead of from the room it
  has, so the slide came out wider than the screen; the spot under the
  pointer was read from `mousemove` alone, and a finger cannot hover, so
  touching the plate reported nothing; and the readout grew when it first
  filled, which on a narrow screen sits above the plate and moved the
  plate out from under the finger that had just touched it. The readout
  is now drawn in its final shape from the start, with the values blank,
  which also shows what is about to be answered. The plate no longer
  moves: measured, not assumed.

* On a narrow screen the readout is pinned to the top of the window, so a
  finger low on a tall slide still sees what it is reading, and the words
  follow the device: a block is tapped rather than clicked, and spots are
  read by dragging across them rather than by hovering.

* `tools/check-viewer.js` gained a stub for the boxes the page measures,
  and two checks: that a touch reads the spot under it, and that the plate
  is drawn to the room it is given rather than to a constant. It still
  asserts nothing about appearance, and every defect above was found by
  looking at a real browser, which is the honest statement of what that
  harness is worth.

# antibodyome 1.2.0

* `view_plate()` opens the printed array in a browser: the four stages, a
  serum selector that scrubs through the cohort, a reference selector when
  more than one is passed, click-to-enlarge on a block, probe search, and
  the full arithmetic of whichever spot is under the cursor — measurement,
  reference, spread, whether the floor bound it, the serum's level, the
  rescaled value and the call. The page is plain HTML, CSS and JavaScript
  written beside the data. It opens from the filesystem, wants no server
  and no network, and **nothing is uploaded**, which is the only
  arrangement fit for sera from identifiable people.

* The division of labour is the feature, not an implementation detail. R
  decides and the page draws. The page rescales for colour and for the
  numbers it reports, using the reference R estimated; it never estimates
  one, and it **never applies the threshold** — calls are read. Measured on
  the APS1 arrays: the payload's rounding moves a rescaled value by about
  1e-6, while the closest any value comes to the threshold is 8e-5. A
  margin of eighty, not of nothing. A second implementation of a threshold
  comparison is how this package already once returned maximal evidence
  where the design supported none, and the page is not given the chance.

* `call_reactivity()` also returns `floored`, which antigens the scale floor
  bound. The object already counted them and threw away which.

* `tools/check-viewer.js` runs the page in node against a stub DOM and
  works every control, because `R CMD check` never opens a browser and the
  JavaScript has no cover in the suite or in CI. It asserts nothing about
  appearance: a page that comes out wrong without throwing still passes.

# antibodyome 1.1.0

* Draw the array as it was printed. `probe_layout()` holds the physical
  position of each probe; `layout_from_gpl()` reads those positions from a
  GEO platform description, trying each identifier column and reporting
  which one it matched and how much of the array it placed;
  `infer_arrangement()` guesses how the blocks tile the slide, which
  platform files record only by block number, by matching the drawn outline
  to the glass. On the ProtoArray v5.1 description the inference returns the
  real 4 by 12 tiling, and a platform that lists one spot of each printed
  duplicate can be drawn as the printed pair with `replicate`.

* `plate_view()` lays one serum out stage by stage, from the deposited value
  to the call, and `plot()` draws it, with `zoom` for a single block and
  `mark` for named probes. `plate_legend()` draws the matching key and
  `probe_block()` finds the block holding a probe. The stages are not all
  the same kind of operation and the help page says which is which: the
  reference of a probe is estimated down its own column, so the step from
  the measured value is not a per-spot rescaling.

* No arithmetic is repeated in the drawing layer. Every value comes from the
  `call_reactivity()` object, which now also returns `location`, the
  per-antigen reference, and `shift`, the per-serum median z that centring
  removes. Keeping them lets a figure show the state before centring exactly,
  rather than re-deriving a reference that could drift from the test it
  illustrates. The additions do not change any result: the 23 parity checks
  against the frozen reference code remain identical bit for bit.

* Arrays whose positions were never deposited get `synthetic_layout()`, a
  deterministic arrangement that is **not** where the probes were printed.
  Such a layout marks itself, and every figure drawn from it carries a
  tinted ground, a dashed border and a standing caption, because a figure is
  cropped into talks and outlives the console that warned about it.

# antibodyome 1.0.3

* Count ties toward the permutation p-value in `kernel_test()`. The observed
  statistic comes from a one-column solve and the permuted ones from a
  k-column solve, so a mathematically exact tie could differ in the last bits
  once the BLAS dispatches by shape. A design whose strata pin the outcome
  then returned the smallest attainable p-value instead of 1, which is
  anticonservative in the worst direction: maximal evidence where the design
  supports none. The guard matches the one `blocked_test()` has always
  carried. Multi-platform checking found it on Linux; Windows and macOS were
  unaffected, as their BLAS returns the same bits for both shapes. The
  analysis functions that carry the main inference never had the defect.
  Verified against the frozen reference code on the archived cohorts: all 23
  parity checks remain identical bit for bit.

# antibodyome 1.0.2

* Document what the experimental label on `test_panels_joint()` and
  `analyze_panels()` promises, and what would retire it. The label covers two
  separate things: that arguments and the returned structure may change
  without a deprecation cycle, and that a result should not carry a published
  claim on its own. The conditions for retiring it, with numeric thresholds,
  are fixed in `logs/antibodyome_criterio_experimental.md` of the research
  monorepo, written before the
  measurements exist. The enumerated and the Monte Carlo path are treated
  separately, because they do not carry the same evidence.
* Put three properties of `analyze_panels()` under test, which the help page
  now states. `decision` never creates a rejection, so its familywise error is
  bounded by the test's. Below `plan$zero_hit_B` no rejection can be reported
  as certified. The route depends only on block sizes and case counts, so the
  labels cannot steer it. The second is checked on a design that does reject:
  with two panels the floor is 921, and the same data come back unresolved at
  199 draws and certified at 921.

# antibodyome 1.0.1

* `antigen_sets()` now reports its own error when no symbol is a known gene
  symbol, instead of letting the annotation package's key error through. The
  guard for symbols that map to no Entrez id was unreachable in that case.
* Cover the working path of `antigen_sets()`. The only test touching it
  asserted the refusal when the Bioconductor packages are absent and skipped
  when they are present, so the set construction itself was never executed
  under either configuration. Four tests now check the size range, that
  membership is restricted to the array, that the terms stay aligned with the
  set names, that the ontology filter returns a subset and nothing else, and
  that the partition collapses the redundant terms.
* Add examples to `validate_data()`, `annotate_antigens()`, `set_terms()` and
  `antigen_sets()`, which were exported with a bare page of arguments.
* Drop `lavaan` from `Suggests`. Nothing in the package referenced it; it was
  left over from an earlier package in this project.
* Correct the 1.0.0 entry below, which claimed the release added the package
  URL and bug reports address. Those were removed from `DESCRIPTION` before
  release because the repository is private.

# antibodyome 1.0.0

* Add three vignettes: a worked analysis from an array to a panel claim,
  the two representations and why choosing between them is not innocent,
  and planning a permutation budget against the two different floors.
* Add the synthetic datasets `antibodyome_example` and `antibodyome_panels`,
  built by `data-raw/example_cohort.R` from a fixed seed. The annotation
  maps sixty probes onto forty antigens, so a set of antigens covers more
  columns than it names, and the panels include an overlap and a target
  absent from the array. The planted signal is a difference in the rate of
  reactivity rather than a uniform shift, because a shift of plausible size
  leaves the calls untouched.
* `permutation_budget()` gains `scores`, `cohorts` and `union`, so a budget
  can be planned for a wider component set, for a cross-cohort conjunction
  and for one hypothesis per panel. It reports the hypotheses entering Holm
  and the union multiplier alongside the family size. The defaults
  reproduce the previous results exactly.
  Combining components into one hypothesis leaves `zero_hit_B` unchanged,
  because the multiplier rises exactly as the family shrinks. Widening the
  components raises it in proportion: for ten panels, moving from the two
  scores to a grid of eight convex combinations of them takes the floor
  from 5,899 draws to 28,041.
* Add a multi-platform check workflow and `inst/CITATION`.

# antibodyome 0.10.0.9000

* Add experimental `analyze_panels()` for a prespecified marginal panel
  or component family. Review coverage, technical batches, final blocks
  and overlap before testing. Exchangeability requires explicit confirmation.
* Choose enumeration or a prespecified Monte Carlo fallback by allocation
  count. Report the minimum budget for a possible resolved rejection and
  flag unresolved results separately from the original method's decision.

# antibodyome 0.9.0.9000

* Add experimental `test_panels_joint()` for one joint hypothesis per
  panel. It combines burden and SKAT on calls and ranks, with exact
  enumeration by default or a prespecified Monte Carlo budget. Holm
  adjustment includes every planned panel.
* Report conservative simultaneous bounds for the enumerated result
  separately from the Monte Carlo decision. The existing `test_panels()`
  interface and its component-level inferences are unchanged.

# antibodyome 0.8.0.9000

* Compare the spread of relative log profiles by group and block with
  profile_dispersion(). Show how much mixed-block weight remains usable
  when a group has too few sera for a variance estimate.
* Add profile_test() for prespecified log-intensity panels, with
  Euclidean and regularized covariance metrics, shared blocked allocations,
  exact enumeration or fixed-budget Monte Carlo, and joint Holm adjustment.
  Report the panel mean contrast and individual deviations with a plot.
* Share the simultaneous binomial bounds between profile and association
  diagnostics. The two analyses address separate hypotheses.

# antibodyome 0.7.0.9000

* Enumerate small blocked designs with test_panels(method = "exact").
  Report the number of allocations, inclusive tail counts and attainable
  p-values including ties. The default remains fixed-budget Monte Carlo.
* Show loss of case and control overlap and the fraction of block weight
  retained when conditioning on outside counts in panel_support().

# antibodyome 0.6.0.9000

* Assess sensitivity to individual sera, participants or batches with
  panel_influence(). Recompute group contrasts and overlap after each
  deletion and report unavailable estimates.
* Describe signed probe scores and their contributions to burden and SKAT
  with panel_scores(). Split observed SKAT into the contribution of the mean
  score and dispersion around the mean. Plot individual probe contrasts.
* Include the same diagnostics for each representation in test_panels().
  Pre-test panel_support() continues to omit observed group contrasts.

# antibodyome 0.5.0.9000

* Run a prespecified family with test_panels(). Use a shared design for
  calls and ranks, inspect support and plot Holm-adjusted decisions with
  simultaneous Monte Carlo bounds. Keep blocked_test() results available.
* Inspect coverage, overlap and within-block variation using panel_support().
  Identify fixed panel totals even when individual probes vary. Report
  exact conditional null expectations for burden and SKAT, block weights
  and the number of possible allocations on a log scale.
* Add a support plot and checks against exhaustive label allocations.

# antibodyome 0.4.0.9000

* Add fixed permutation budget planning and simultaneous Monte Carlo
  bounds for raw and Holm-adjusted tail probabilities.
* Audit a single complete family or combine both marginal representations.
  Report signed burden contrasts per matched probe and flag missing support.
  Existing blocked_test outputs and the permutation algorithm are unchanged.

# antibodyome 0.3.0.9000

* Compare target identities, prevalence and exact group intersections.
  Compute expected accumulation at matched sample sizes without resampling.
* Summarize Jaccard and Sorensen distances within and between groups,
  reporting undefined pairs. Explore centred log intensities with PCA or
  binary composition with PCoA and inspect negative eigenvalue mass.
* Add rank abundance for linear signals, optional ggplot2 graphics and
  cross-checks against vegan on a binary example.

# antibodyome 0.2.0.9000

* Extend quality control to technical batches, processing order, replicate
  pairs, symbol coverage and sample plots.
* Compare unadjusted global and panel shifts across normalization methods.
  Preserve input measurements, the scale and processing parameters.
* Describe nonnegative linear weights using Hill numbers, Shannon entropy,
  Simpson concentration, Gini and observed coverage.

# antibodyome 0.1.0.9000

* Assemble and subset experiments by verified IDs from matrices, data frames,
  delimited files or a selected SummarizedExperiment assay.
* Inspect missingness, saturation, dispersion and block support. Describe
  and plot probe-level breadth and prevalence using a cohort reference.
* Use experiment metadata in `blocked_test()` or keep the matrix interface.
  Run examples without clinical data with `simulate_antibodyome()`.

# antibodyome 0.0.0.9000

* `blocked_test()` uses a within-cohort reference, fixed Monte Carlo
  budget and design blocks. It reports overlap at identical outside
  counts and supports a separate analysis of relative intensity by ranks.
* `cohort_conjunction()` tests the same score in two complete families
  and adjusts across all sets and both scores with Holm. It checks target
  symbols, multiplicities, thresholds and the declared family size.
* Earlier descriptions below document development. Control-based calls
  held fixed during label shuffling do not establish exchangeability.
  The coordination ratio is exploratory. See the A18–A22 research log.

## Historical implementation through A17

* First pieces: `call_reactivity()`, `antigen_sets()` and
  `disjoint_partition()`, ported from the validation scripts behind the
  thesis and checked to reproduce them exactly on all three arrays
  (`examples/antibodyome/verify_parity.R`).

* `kernel_test()`: burden and SKAT score tests for antigen sets against a
  permutation null, in three stages of resampling, parallel over sets, with
  the per-set seeding that makes a rerun reproduce. The reactivity count
  outside the set is the default nuisance; `nuisance = "level"` reproduces
  the older analyses and warns. The control-based weighting that inflated
  type I error to 52% is not offered.

* `burden_test()`: the negative binomial rate ratio of A1, offset by the
  serum's total reactivity, with a likelihood ratio test, a Wald interval and
  a separation flag. Documents what the offset assumes, namely that a set's
  count is proportional to how broad the serum's repertoire is, and where
  that fails it manufactures depletion. Checked on the validation arrays,
  where it holds; see `offset_check()`.

* `[.antibodyome_reactivity`: select sera for one arm of a comparison from
  calls made once on the whole array. Antigens cannot be dropped, because
  that would change what the reactivity count means.

* `offset_check()`: refits each set with the serum's total reactivity as a
  free covariate instead of as an offset, so a user can see on their own
  array whether `burden_test()`'s proportionality assumption holds. On the
  validation arrays it does.

* `coordination()`: the gate that says whether a latent model over the
  antigen sets is worth fitting. Two corrections to the analysis it comes
  from are built in. Its null permutes the sera within each set's count,
  rather than reshuffling the antigens between sets, which redistributes
  coordination instead of destroying it and makes the ratio fall as
  coordination rises. And the nuisance it conditions on is the reactivity
  count outside each set, since conditioning on the whole-array total
  correlates the residuals by construction and opens the gate on noise.
  Both defects are held down by tests.
