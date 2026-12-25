# Build the two example objects shipped in data/. Run from the package root:
#   Rscript --vanilla data-raw/example_cohort.R
# Nothing here reads real data. Every value is simulated from the fixed seed
# below, so the objects are reproducible and carry no participant information.
# They exist so that examples and vignettes can show a realistic annotation,
# with several probes per antigen and panels that overlap, which
# simulate_antibodyome() does not produce.

stopifnot(file.exists("DESCRIPTION"))
# Development-time script: load the sources in place rather than requiring an
# installed copy, so the data can be rebuilt before the package is installed.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
set.seed(20261224L)

n_sera <- 48L
batches <- rep(c("A", "B", "C", "D"), each = n_sera / 4L)
# Balance the groups inside every batch, so blocked tests have mixed blocks.
group <- unlist(lapply(split(seq_len(n_sera), batches),
                       function(ix) rep(0:1, length.out = length(ix))))
metadata <- data.frame(sample_id = sprintf("serum%02d", seq_len(n_sera)),
                       group = as.integer(group), batch = batches,
                       row.names = NULL, stringsAsFactors = FALSE)

# Forty antigens on sixty probes: the first twenty are printed twice, which is
# what makes the probe-to-antigen mapping many-to-one.
antigens <- sprintf("AG%02d", seq_len(40L))
symbol <- c(rep(antigens[1:20], each = 2L), antigens[21:40])
probe_id <- sprintf("probe%02d", seq_along(symbol))
annotation <- data.frame(probe_id = probe_id, symbol = symbol,
                         row.names = NULL, stringsAsFactors = FALSE)
n_probes <- length(probe_id)

# A log-scale baseline with probe-specific levels and a per-serum offset, the
# shift that call_reactivity() removes by centring each serum.
baseline <- rnorm(n_probes, mean = 7.2, sd = 0.55)
intensities <- matrix(rnorm(n_sera * n_probes, sd = 0.45), n_sera, n_probes,
                      dimnames = list(metadata$sample_id, probe_id))
intensities <- sweep(intensities, 2L, baseline, "+")
intensities <- intensities + rnorm(n_sera, sd = 0.35)

# The planted signal is a difference in the *rate* of strong reactivity, which
# is what a blocked test of binary calls actually compares. A uniform mean
# shift of plausible size stays under the three-deviation threshold and would
# leave the calls untouched. Reactivity belongs to the antigen, so a spike hits
# every probe printed for it, with independent measurement noise on each.
# secretory: cases react more often to all eight antigens, so the probe
#   contrasts share a direction and burden summarises them well.
# cytoskeletal: cases react more often to four antigens and controls to the
#   other four, so the contrasts cancel and only the variance component sees it.
# nuclear and the background antigens: the same rate in both groups.
rate_case <- stats::setNames(rep(0.12, length(antigens)), antigens)
rate_control <- rate_case
rate_case[antigens[1:8]] <- 0.50
rate_control[antigens[1:8]] <- 0.10
rate_case[antigens[9:12]] <- 0.50
rate_control[antigens[9:12]] <- 0.10
rate_case[antigens[13:16]] <- 0.10
rate_control[antigens[13:16]] <- 0.50
# One reactivity probability per antigen and serum, antigens by sera.
is_case <- as.numeric(metadata$group == 1L)
prob <- outer(rate_case, is_case) + outer(rate_control, 1 - is_case)
dimnames(prob) <- list(antigens, metadata$sample_id)
reactive <- matrix(rbinom(length(prob), 1L, prob) == 1L,
                   nrow(prob), ncol(prob), dimnames = dimnames(prob))

# Strong reactivities, well clear of the threshold, with varying magnitude.
amount <- matrix(runif(length(reactive), 2.2, 4.4), nrow(reactive),
                 ncol(reactive))
amount[!reactive] <- 0
intensities <- intensities + t(amount)[, match(annotation$symbol, antigens)]

# A small shared mean shift on the secretory panel as well, so the two
# representations do not tell exactly the same story.
lift <- numeric(n_probes)
lift[annotation$symbol %in% antigens[1:8]] <- 0.45
intensities <- intensities + outer(metadata$group, lift)

antibodyome_example <- antibodyome(intensities, metadata, annotation,
                                   scale = "log")
antibodyome_example$history[[1]] <- list(
    action = "simulate", script = "data-raw/example_cohort.R",
    seed = 20261224L, rng = RNGkind(), n = n_sera, p = n_probes,
    note = "Synthetic data. No participant contributed to it.")

# Panels are antigen symbols, matched against annotation$symbol. The list
# deliberately includes an overlap and a target absent from the array.
antibodyome_panels <- list(
    secretory = antigens[1:8],
    cytoskeletal = antigens[9:16],
    nuclear = antigens[17:26],
    overlapping = antigens[5:12],
    absent = sprintf("AG%02d", 90:95))

dir.create("data", showWarnings = FALSE)
save(antibodyome_example, file = "data/antibodyome_example.rda",
     compress = "xz", version = 2)
save(antibodyome_panels, file = "data/antibodyome_panels.rda",
     compress = "xz", version = 2)
cat("Wrote data/antibodyome_example.rda and data/antibodyome_panels.rda\n")
