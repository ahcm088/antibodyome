# antibodyome

<!-- badges: start -->
[![R-CMD-check](https://github.com/ahcm088/antibodyome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ahcm088/antibodyome/actions/workflows/R-CMD-check.yaml)
[![r-universe](https://ahcm088.r-universe.dev/badges/antibodyome)](https://ahcm088.r-universe.dev/antibodyome)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D%204.1-blue.svg)](https://cran.r-project.org/)
<!-- badges: end -->

R tools for antigen-set comparisons on protein arrays.
Assign sets without inspecting case labels. Process cohorts separately and
check whether cases and controls can reasonably exchange labels within
each block. Recorded order, batch and collection can defeat that assumption.

## Where to start

Three vignettes carry the argument; this README is the function tour.

* `vignette("getting-started")` takes one analysis from an array to a claim
  about a prespecified antigen set, stopping where it could go wrong.
* `vignette("relative-intensity")` shows two specific ways the choice
  between reactivity calls and relative intensity can mislead, including
  why a response shared by many patients can vanish from an outlier count.
* `vignette("permutation-budget")` separates the budget at which a
  rejection becomes possible from the one at which it becomes certifiable.

They use `antibodyome_example` and `antibodyome_panels`, synthetic data
shipped with the package. Its annotation puts sixty probes on forty
antigens, so a set of antigens covers more columns than it names, and the
panels include an overlap and a target absent from the array.

## First analysis without patient data

Install with
`install.packages("antibodyome", repos = "https://ahcm088.r-universe.dev")`.
That universe builds binaries for R release, oldrel and devel; on an R older
than those, add `type = "source"`, which costs nothing here because the
package has no compiled code. You can also install from GitHub with
`remotes::install_github("ahcm088/antibodyome")`, or from a local copy with
`R CMD INSTALL .` at the package root, or use `pkgload::load_all()` in a
development session. The example uses synthetic
log intensities. The shift affects P1 and P2 in cases.

```r
library(antibodyome)
x <- simulate_antibodyome(n = 80, p = 100, effect = 2, seed = 9)
summary(x)
qc <- quality_control(x, group = "group", strata = "batch")
qc$blocks
head(qc$probes)

d <- describe_repertoire(x)
head(d$samples)
plot(d)
plot(d, type = "prevalence")

panels <- list(first = paste0("P", 1:10), second = paste0("P", 11:20))
fit <- test_panels(x, panels, "group", "batch", measure = "both", B = 9999)
print(fit)
fit$results[c("measure", "set", "score", "n_overlap", "n_varying",
              "delta_per_probe", "holm", "precision")]
if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit)
```

This example specifies both measurements before testing. Use
`fit$results$holm` for the family of eight tests. The two tables in
`fit$tests` retain original within-measure adjustments for compatibility.
`fit$support$calls` and `fit$support$ranks` show what contributed to the
comparison. The plot shows simultaneous Monte Carlo bounds and the decision
from the fixed number of draws. Only the burden contrast has a sign.
Set `measure = "calls"` (default) or `measure = "ranks"` for a single
prespecified representation. The wrapper never chooses the best result.

### Check the design and run a planned family (experimental)

Choose one question before comparing groups. Use `question = "panel"`
for one joint test per set or `question = "component"` for the four
combinations of calls, ranks, burden and SKAT per set. Both use the
full planned Holm family. The workflow starts with a single log-scale
cohort. Decide on processing and any technical restrictions in advance.

```r
x <- simulate_antibodyome(n = 12, p = 20, seed = 41)
sets <- list(first = paste0("P", 1:4), missing = "absent")
review <- analyze_panels(x, sets, "group", question = "panel", batch = "batch")
review$qc$blocks
review$qc$coverage
review$plan
# In this illustration, assume exchanges within batches are justified.
out <- analyze_panels(x, sets, "group", question = "panel", batch = "batch",
                      exchangeable = TRUE)
print(out)
```

The default is a design review without tests. In real studies justify
exchangeability from the study design. The function crosses supplied
`strata` with `batch`. Without either, all samples share a single block.
Inspect `out$reason` and `out$blocks`. If no block contains both groups,
the workflow abstains. When overlap is partial, all sera enter the
transformations and only mixed blocks contribute to the contrast.

The default enumeration limit is 100,000 allocations. Above the limit
the function abstains unless you supplied a fixed budget `B` sufficient
to reach the first Holm cutoff. Prespecify the limit, budget and seed.
In `out$results`, `reject` describes the original method and `decision`
adds a precision check. Monte Carlo disagreement with either simultaneous
bound is marked `unresolved`. Even strong signals can remain unresolved.
Do not keep resampling. See `out$fit` for the full test and support tables.
An absent set remains in the family as unsupported. A constant total
can leave SKAT informative when burden is fixed.
Use `out$plan$zero_hit_B` when planning the budget. Below this floor
no rejection can be resolved, even with no exceedances. Above it the
bounds may still be wide.

### One question per panel (experimental)

Use `test_panels_joint()` when the planned claim is a difference in a
panel without specifying which score or representation carries it. It
combines burden and SKAT on threshold-3 calls and fractional ranks.
Choose the family in advance. Looking at both analyses and retaining the
smaller p-value would require additional correction.

```r
small <- simulate_antibodyome(n = 12, p = 20, seed = 41)
groups <- rep(0:1, 6)
blocks <- rep(1:3, each = 4)
sets <- list(first = paste0("P", 1:4), second = c("P4", "P5"))
joint <- test_panels_joint(small, sets, groups, blocks)
joint$results
joint$support$ranks$panels
```

The default enumerates the full design and stops above 100,000
allocations. For larger designs choose a fixed budget before testing.
Using the first example's data, a Monte Carlo analysis would be

```r
mc <- test_panels_joint(x, panels, "group", "batch",
                        method = "monte_carlo", B = 39999, seed = 42)
mc$results[c("set", "holm", "reject", "holm_lower", "holm_upper", "precision")]
```

Both representations must be jointly exchangeable within blocks under
each panel null. Outside matching is unavailable. Each allocation uses
the same labels across panels and components. The exact test (A4)
recalibrates the minimum over four components. The Monte Carlo version
(T4) allows a tied group of scores to cross the empirical cutoff within
a prespecified tolerance. `reject` uses the chosen method and Holm across
panels. The simultaneous bounds target the exact A4 result. If
`precision` is `unresolved`, those bounds cannot establish which side
of the cutoff the exact adjusted p-value falls on. This can happen even
when T4 rejects. Report the uncertainty and avoid rerunning until a
desired decision appears. See `?test_panels_joint` for computational limits.

### What the power simulations showed

In a simulation with 45 cases per block of 60, independent background
probes and rare large shifts in four probes out of 20, binary burden
detected 53.75% of aligned alternatives and binary SKAT detected 1.85%.
For opposite signs those rates were 0.70% and 64.60%. Frequent, moderate
shifts were largely missed by binary calls. Rank sensitivity to these
shifts declined sharply with within-panel correlation. These results are
specific to the simulated designs. The prespecified comparisons,
limitations and reproduction commands are in the power study A25.3,
recorded in the research monorepo described under *Provenance* below.

In a separate partial-null study, A25.4,
all 24 simultaneous upper bounds for family-wise error were below the
prespecified simulation tolerance of 6.5% at a 5% nominal level. Detection
fell below 1% in some correlated, unbalanced designs. These simulations
cover fixed marginal families. They do not validate automatic selection
or exchangeability after conditioning on outside counts.

## Importing a cohort

The first file has a `sample_id` column and one numeric column per probe.
Use one row per sample in the metadata and one row per probe in the annotation.
Keys must be unique and complete. Reordering either table is safe. An example
of the three file headers and first records follows.

```text
intensities.csv       samples.csv             probes.csv
sample_id,P1,P2       sample_id,group,batch   probe_id,symbol
001,6.20,5.31         001,0,A                 P1,IL6
002,6.15,5.03         002,1,A                 P2,IL6
```

```r
x <- read_antibodyome("intensities.csv", "samples.csv", "probes.csv",
                      scale = "log")
validate_data(x)
summary(x)
qc <- quality_control(x, group = "group", strata = "batch")
qc$samples[qc$samples$missing > 0, ]
qc$probes[qc$probes$missing > 0, ]
```

For objects in memory, use `antibodyome(Y, metadata, annotation, scale = "log")`
with sample IDs in the matrix row names and probe IDs in the column names.
For a Bioconductor experiment, use `antibodyome(se, assay = "signal", scale = "log")`.
The importer transposes the selected assay into a dense sample-by-probe
matrix and uses its column and row annotations.

* Declare the scale of the input. The importer does not transform the data.
  Missing intensities are accepted for QC. The experiment interface requires
  complete log intensities for reactivity summaries and blocked tests.
* Code controls as 0 and cases as 1 or use a factor with cases second.
  Supply the measurement ceiling in `saturation` only if it is known on the
  input scale. Mixed blocks indicate overlap, without establishing that
  labels may be exchanged. No automatic filtering or imputation is applied.
* Each probe contributes separately, even when symbols repeat. Both P1 and
  P2 in the file example contribute to a set containing IL6. If the symbol
  column is absent, specify sets in terms of probe IDs.
* `subset(x, samples = x$metadata$batch == "A")` selects samples by a mask.
  `annotate_antigens(x, new_annotation)` updates columns by probe ID.
  Keep the returned object. Inspect import and selection records in `x$history`.
  Define the cohort and probe universe before computing reference values.

## Inspect processing before testing

Use `strata` for the intended permutation blocks and `batch` for technical
batches. They can differ. When every batch contains a single group, the
design cannot distinguish a group shift from a batch shift. Supply real
processing order and technical replicate IDs only when recorded.

```r
x <- simulate_antibodyome(n = 40, p = 30, effect = 1)
panel <- paste0("P", 1:4)
qc <- quality_control(x, group = "group", batch = "batch",
                      sets = list(targets = panel))
print(qc)
qc$batches
qc$coverage
plot(qc)
plot(qc, type = "missing")

compare_normalizations(x, probes = panel, group = "group")
z <- normalize_array(x, method = "median")
stopifnot(identical(z$original$intensities, x$intensities))
```

Use `run_order` for the processing order and `replicates` to request all
within-ID technical pairs. Inspect `qc$replicates` for the number of paired
measurements, rank correlation and median absolute discrepancy. Correlation
can stay high despite a systematic shift. Missing correlations indicate
insufficient variation or fewer than three observations. Set coverage counts
distinct matched symbols, whereas the test still counts probes.

The default processing method is `"none"`. `"median"` and `"quantile"` can
erase genuine global changes. Only use `"reference"` with prespecified
stable control probes. Compare methods from the same input. Predefine
the analysis before examining group differences. The sensitivity table
does not adjust for covariates or choose the inferential procedure.

For nonnegative linear weights with a meaningful zero, use
`repertoire_diversity(x_linear)` before any log transformation. Setting
`missing = "observed"` reports the measured fraction and computes indices
over that subset. Different coverage can change effective richness. Check
the meaning of the background, repeated targets and zeroes before attaching
a biological interpretation. For log2 processing of positive linear data
use `normalize_array(x_linear, log2_offset = 0)`.

## Which targets are shared?

Compute calls once for the cohort, before splitting by clinical group.
The lower threshold here illustrates plots on simulated data.

```r
x <- simulate_antibodyome(n = 80, p = 100, seed = 9)
d <- repertoire_composition(x, group = "group", threshold = 1.5)
summary(d)
head(d$targets)
head(repertoire_accumulation(d))
repertoire_heterogeneity(d, "jaccard")
pc <- repertoire_ordination(x, group = "group")
if (anyNA(repertoire_distance(d))) {
    # Inspect empty samples before attempting PCoA.
    print(subset(d$samples, breadth == 0))
} else {
    coords <- repertoire_ordination(d)
    print(coords$negative_fraction)
}
if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot(d, type = "prevalence", top = 12)
    plot(d, type = "sharing")
    plot(d, type = "accumulation")
    plot(d, type = "rank")
    plot(pc)
}
```

* A named 0/1 matrix of complete calls is also accepted. For log-scale
  experiments, `unit = "symbol"` counts a symbol once per serum if any of
  its probes is positive. Additional probes increase that opportunity.
  This descriptive choice leaves the probe-level tests unchanged.
* Read the presence digits in `d$targets$pattern` in the order of
  `rownames(d$counts)`. A target observed in only one group may be rare
  in the others. Curves average over subsets of sera without replacement,
  keeping the calls fixed. By default they end at the smallest group size.
  Set `common = FALSE` for the full curves.
* `repertoire_distance(d, "sorensen")` and the default Jaccard distance
  ignore shared absences. Two empty sera have undefined distance.
  `repertoire_ordination(d)` performs PCoA and stops on undefined pairs.
  The simulation above includes an empty pair with the specified seed
  under R 4.4.1. Retain those samples in the descriptive tables.
  Check the negative eigenvalue mass and the fraction on each positive
  axis before interpreting a map. Pairs that share a serum are dependent.
* Ranked prevalence sorts targets separately within each group.
  For the distribution of signal within a serum, use
  `rank_abundance(x_linear)` on complete nonnegative linear weights.
  All composition plots return ggplot2 objects that can be customized.

## See the array a call came from

Four stages separate a measurement from a call: the value, the distance
from the probe's reference in units of its spread, the same after the
serum's own level is removed, and the call itself. Drawn on the printed
array, each one is a picture.

```r
Y <- matrix(rnorm(2000, 8, 0.5), 25, 80,
            dimnames = list(paste0("s", 1:25), paste0("ag", 1:80)))
Y[16:25, c(7, 33, 61)] <- Y[16:25, c(7, 33, 61)] + 4
r <- call_reactivity(Y, controls = 1:15)

l <- synthetic_layout(colnames(Y), block_size = c(10, 8))
v <- plate_view(r, l, serum = "s20", measured = Y)
plot(v, mark = c("ag7", "ag33"))
plot(v, stage = "centred", zoom = 1)

p <- view_plate(r, l, measured = Y, dir = tempfile(), browse = FALSE)
```

`probe_layout()` holds the physical position of each probe, and
`layout_from_gpl()` reads those positions out of a GEO platform
description, reporting which identifier column it matched and how much of
the array it placed. Without deposited coordinates, `synthetic_layout()`
arranges the probes to be looked at, and says so **on the figure itself**,
not only in a message: a figure outlives the console that warned about it.

`view_plate()` writes a small page beside the data and opens it in the
browser on your machine: the four stages, a serum selector, probe search,
click to enlarge a block, and the arithmetic of whichever spot is under
the cursor. It reads from the filesystem, wants no server and no network,
and uploads nothing, which is the only arrangement fit for sera from
identifiable people. R decides and the page draws: it rescales for colour,
never estimates a reference, and never applies the threshold — the calls
it shows are the ones `call_reactivity()` made.

## How much information reaches each test?

Use the same log-scale experiment and settings as for testing.

```r
x <- simulate_antibodyome(n = 80, p = 100, seed = 9)
panels <- list(first = paste0("P", 1:10), second = paste0("P", 11:20))
s <- panel_support(x, panels, "group", "batch", condition = "outside")
print(s)
s$blocks
s$probes
if (requireNamespace("ggplot2", quietly = TRUE)) plot(s)
panel_support(x, panels, "group", "batch", measure = "ranks")
```

* `no_probes` means that none of the requested symbols was measured.
  `no_overlap` means there is no block with both cases and controls.
  Matching on the number of calls outside a panel can remove overlap.
* With `no_variation`, all matched probes are constant within each mixed
  block. Differences between blocks alone cannot inform the comparison.
  With `constant_total`, individual probes vary but their sum stays fixed,
  leaving the burden score at zero for every permitted allocation.
* `variable_total` indicates variation of the sum. Even then all squared
  scores could tie, for example with only two exchangeable sera. The null
  expectations in `s$panels` describe score scale. They do not measure power.
  Keep the planned family intact even when support is poor.

## Why can burden and SKAT disagree?

For each probe the signed score compares cases to controls within blocks.
Burden squares the sum of those scores. SKAT adds their squares, so opposite
signs can cancel in burden and still contribute to SKAT. Inspect
`fit$scores$ranks` or `fit$scores$calls` after `test_panels()`. The same
descriptive tables are available without drawing any permutations.

```r
a <- c(1, 1, 2, 4, 5, 6)
y <- cbind(A = a, B = a, C = -a, D = 0, E = 0, F = 0, G = 0)
rownames(y) <- paste0("S", 1:6)
x <- antibodyome(y, scale = "log")
sets <- list(aligned = c("A", "B"), opposed = c("A", "C"))
s <- panel_scores(x, sets, rep(0:1, each = 3), measure = "ranks")
s$panels[c("set", "delta", "burden", "skat", "mean_fraction")]
s$probes
if (requireNamespace("ggplot2", quietly = TRUE)) plot(s, set = "opposed")
```

Both panels have SKAT 1.125. The aligned panel has burden 2.25 and a
summed contrast of 1. Opposing scores give zero for both quantities.
For p matched probes, SKAT equals burden divided by p plus the sum of
squared deviations from the mean score. The first term as a share of
SKAT is `mean_fraction`, undefined at zero SKAT. Sampling noise and
unequal probe weights can change the split. This display cannot establish
heterogeneity or identify significant probes. Keep the original test family.

## Can profiles differ in the presence of a common shift?

Use `profile_test()` for a prespecified comparison of relative **log
intensities** measured in comparable units. It removes the mean of the
matched probes separately for each serum. A shared shift can differ by
serum, batch or group. This is a different question from comparing binary
calls or fractional ranks in `test_panels()`.

```r
x <- simulate_antibodyome(n = 12, p = 24, seed = 11, effect = 2)
sets <- list(first = paste0("P", 1:6), all = paste0("P", 1:24))
spread <- profile_dispersion(x, sets, "group", "batch")
spread$blocks
spread$panels
fit <- profile_test(x, sets, "group", "batch", method = "exact")
fit$panels[c("set", "mean_delta", "rms_deviation", "covariance_rank")]
fit$results[c("set", "metric", "p", "holm", "status")]
if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit, set = "first")
```

The panel mean and deviations are descriptive. The two tests compare
centred profiles using equal weights and a fixed regularized inverse
covariance. They share permutations. Holm covers both metrics and all
requested sets. For larger allocation spaces, use a fixed budget such
as `profile_test(x, sets, "group", "batch", B = 9999, seed = 15)`.
If a claim can come from several analyses, plan a larger family in advance.

The null requires exchangeability of the **centred profiles** within
blocks. Equal mean contrasts across probes alone cannot guarantee it.
Unequal residual variances and technical effects can change rejection
rates. The plot does not assign probe-level significance. Repeated symbols
contribute once for each probe. A different normalization may change the
profile and must be chosen independently of the test outcome.

`profile_dispersion()` estimates the root mean square of the probe standard
deviations after centring each serum. The panel comparison includes only
blocks with at least two sera in each group. Check `weight_fraction` and
the per-block estimates. A ratio near one cannot rule out differences in
covariances or other violations of exchangeability. Avoid selecting a
test metric or excluding a batch based on this diagnostic.

The A26.1 study in the monorepo carries a paired example together with
calibration and stress scenarios.

## Does one serum or batch drive the contrast?

```r
x <- simulate_antibodyome(n = 80, p = 100, seed = 9, effect = 2)
panels <- list(first = paste0("P", 1:10), second = paste0("P", 11:20))
by_serum <- panel_influence(x, panels, "group", "batch", measure = "ranks")
by_batch <- panel_influence(x, panels, "group", "batch", measure = "ranks",
                            unit = "batch")
by_serum$panels
by_batch$deletions
if (requireNamespace("ggplot2", quietly = TRUE)) plot(by_serum, set = "first")
```

With repeated measures, use a subject ID as `unit` to remove all samples
from each person together. Each refit recomputes the reactivity reference
or ranks, group weights and applicable outside counts. Earlier normalization
stays fixed. Inspect the mean signed probe contrast and the root mean
square of those contrasts. Check the number of available refits, status
and overlap before interpreting a change. The deletion estimates do not
give a confidence interval or a rule for excluding samples.

## Plan the family and check Monte Carlo precision

Choose the panels, cohort, blocks, representations and budget before testing.
For ten panels, burden and SKAT form 20 hypotheses per representation.
If either calls or ranks can support a claim, plan for 40 and adjust jointly.

```r
permutation_budget(n_sets = 10, representations = 2)
# One hypothesis per panel instead of one per component, as in the joint
# test; a cross-cohort conjunction; and a wider set of components.
permutation_budget(10, representations = 2, union = TRUE)
permutation_budget(125, cohorts = 2)
permutation_budget(10, representations = 2, scores = 8, union = TRUE)
x <- simulate_antibodyome(n = 80, p = 100, seed = 9)
panels <- split(x$annotation$symbol, rep(1:10, each = 10))
a <- blocked_test(x, panels, "group", "batch", B = 9999, seed = 25)
b <- blocked_test(x, panels, "group", "batch", B = 9999, seed = 25,
                  measure = "ranks")
d <- permutation_diagnostics(a, b)
head(d[c("set", "measure", "score", "delta_per_probe", "holm",
         "holm_lower", "holm_upper", "reject", "precision")])
```

The minimum budget makes the first cutoff attainable. The larger zero-hit
budget makes the simultaneous upper bound reach it if no permutation is as
extreme. Neither guarantees precision when the true tail is near the cutoff.
Collapsing components into one hypothesis per panel leaves the zero-hit
budget unchanged, because the union multiplier rises exactly as the family
shrinks. Widening the components raises it in proportion: for ten panels,
replacing the two scores by a grid of eight combinations of them moves the
floor from 5,899 draws to 28,041.
The finite-budget decision uses the [plus-one correction](https://pubmed.ncbi.nlm.nih.gov/21044043/).
The precision flag compares [Holm](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)
adjustments of simultaneous [exact binomial bounds](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/binom.test.html)
with alpha. These bounds describe random draws conditional on the data.
They provide no confidence interval for a biological effect.

* `unresolved` means that finite simulation precision leaves both ideal
  decisions possible. Report the uncertainty. Extending sampling until a
  result crosses the threshold invalidates this fixed-budget design.
* `unsupported` identifies missing probes or no mixed blocks. These rows
  remain in the family with p = 1. No fictitious draw counts are assigned.
* `delta_per_probe` divides the weighted burden contrast by matched probes.
  Its units are a difference in mean positivity for calls, or a difference
  in mean fractional rank for ranks. The quadratic SKAT score has no sign.
* Use complete, unrounded results from the same design. Verify sample
  identities and coding separately. Do not pool cohorts with this function.

## Enumerate a small design and inspect the cost of matching

For a conditional comparison, decide in advance whether case labels can
be exchanged within the combination of batch and outside count. That
assumption is specific to each panel. When the disease itself changes
outside reactivity, interpret the resulting contrast descriptively.

```r
x <- simulate_antibodyome(n = 16, p = 30, seed = 11)
panels <- list(first = paste0("P", 1:5), second = paste0("P", 6:10))
s <- panel_support(x, panels, "group", "batch", condition = "outside", threshold = 1)
s$panels[c("set", "base_overlap", "n_overlap", "lost_cases", "lost_controls",
           "weight_retained", "log10_allocations")]
fit <- test_panels(x, panels, "group", "batch", condition = "outside",
                   threshold = 1, method = "exact")
fit$results[c("set", "score", "allocations", "tail_count", "min_p", "p", "holm")]
if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit)
```

Each feasible allocation within blocks contributes once, including the
observed labels. The smallest attainable p-value accounts for ties and
can exceed the reciprocal of the allocation count. With no mixed blocks
or no matched probes the test stays in the family at p = 1. The default
limit is 100,000 allocations per supported panel. Exceeding it stops the
analysis without silently switching methods. Omit B, seed and conf.level
for exact tests. Their results need no Monte Carlo precision audit.

The retained weight compares the sum of cases times controls divided by
block size before and after matching. It can decrease even with all sera
retained. Good overlap alone cannot establish exchangeability. The
conditional study A25.5 in the monorepo measures what it does and does not
settle.

## Comparing two cohorts using matrices

```r
library(antibodyome)
set.seed(9)
Y <- matrix(rnorm(80*100), 80, dimnames=list(NULL,paste0("p",1:100)))
group <- rep(0:1,40)
panels <- list(A=colnames(Y)[1:10], B=colnames(Y)[11:20])
run <- function(rows) blocked_test(Y[rows,], panels, group[rows], B=9999)
cohort_conjunction(run(1:40),run(41:80))
```

* `blocked_test()` estimates per-probe median and MAD from all sera in the
  cohort and thresholds after serum centring. Case-rich cohorts can mask
  common responses. Set `measure="ranks"` to test relative intensity instead.
* `condition="outside"` restricts comparisons of calls to identical outside
  counts. Inspect `n_overlap`. Sparse overlap can make a test uninformative.
* Holm covers all supplied sets and both scores for one analysis. Freeze the
  family, representation and permutation budget in advance. For m sets,
  B+1 must reach 2m/alpha to make the first Holm cutoff attainable.
* `cohort_conjunction()` uses the same score in both cohorts. Check the
  identities of probes, case coding and preprocessing before fitting.
  A shared association can involve different probes in the two cohorts.
* `antigen_sets()` and `disjoint_partition()` support GO analyses.
  Disjoint sets may remain dependent. `coordination()` is exploratory.
* `call_reactivity()`, `kernel_test()`, `burden_test()` and `offset_check()`
  retain the earlier workflow. Permuting labels with calls derived from
  those labels held fixed lacks an exchangeability guarantee.

## Provenance

This repository holds the package. It was extracted from a research
monorepo that also holds the dated protocols, the numbered studies cited
above by their labels (A25.3, A25.4, A25.5, A26.1 and the rest), the
aggregate result tables, the reproduction scripts and two manuscripts.
That monorepo stays private while the thesis is unpublished, so the
studies named here cannot be opened from outside yet. Where a number
appears in this README it was measured; the protocol that fixed it in
advance is in the monorepo, not here.

The experimental label on `test_panels_joint()` and `analyze_panels()` is
governed by a dated criterion with thresholds fixed before the
measurements, also in the monorepo. The help pages of both functions
describe the conditions and name the file.

MIT license.
