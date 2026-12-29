source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_visibility/historical/flank_depth"
prior <- "29_visibility/tables"
audit <- "verification/chromatin/flank_depth"
replay <- function(name) record(audit, name)
groups <- new("cohorts.tsv")
roster <- new("roster.tsv")
stopifnot(!file.exists(file.path(reference, "mask_all_metrics.tsv")),
          !file.exists(file.path(reference, "k36_side_visibility_effects.tsv")),
          !file.exists(file.path(reference, "mask_shares_effects.tsv")))
planned <- old("mask_h3k27_libraries.tsv")[order(stage,condition,rep)]
actual <- old("mask_subset_sources.tsv")
stopifnot(identical(roster$run, planned$run_accession),
          identical(roster$mapped, roster$run %in% actual$run),
          identical(roster$role == "balanced", roster$run %in% actual[complete_pairs == TRUE, run]),
          setequal(roster[role == "absent", run], c("SRR37101604", "SRR37101607", "SRR37101603")),
          identical(roster[role == "count only", run], "SRR37101506"))
print(groups[, .(n = .N, fixed_shape = unique(fixed_shape), can_fit = unique(can_fit)), by = panel])

# The selected fragment offsets and every flank count are integers.
# Expected sums multiply an integer total by a depth ratio. One final
# binary64 conversion at totals near 100,000 allows 1e-10 absolute.
checks <- new("trial_counts.tsv")
hashes <- replay("flank_hashes.tsv")
keys <- c("run","method","trial")
columns <- names(hashes)
compare_tables("29v20c_hashes", checks[, ..columns], hashes, keys)
measured <- replay("k36_side_visibility_draws.tsv")
columns <- names(measured)
compare_tables("29v20c_counts", checks[, ..columns], measured, keys, "expected_sum", 1e-10)
partial <- record(prior, "subset_hashes.tsv")
q <- checks[run %in% roster[role == "balanced", run], .(id = run, reference = method, trial, selected_sha)]
setnames(partial, "key", "id")
compare_tables("29v20c_subset", q, partial[, !"counts_sha"], c("id", "reference", "trial"))
flanks <- new("flanks.tsv.gz")
previous <- record(prior, "mask_subset_counts.tsv.gz")
ids <- previous[flanks, on = c("panel", "region", "key"), which = TRUE]
stopifnot(!anyNA(ids), !anyDuplicated(ids), identical(previous$start[ids], flanks$start),
          identical(previous$end[ids], flanks$end))
observed <- readRDS(file.path(prior, "subset_draws.rds"))
tested <- readRDS(file.path(out, "flank_trials.rds"))
for (ref in names(tested)) {
  runs <- dimnames(observed[[ref]])[[2]]
  stopifnot(all(tested[[ref]][,runs,] == observed[[ref]][ids,,]))
  cat(ref, length(tested[[ref]][,runs,]), "overlapping interval counts matched exactly\n")
}

# Keep the same scale and solver tolerances as check_29v18_20.R.
# Flag all sample sign changes in their own table. Permit a difference
# of sign only when no thinning occurred and both absolute values are
# below 1e-9. There are no sign exceptions for any fitted estimate.
terms <- c("region", "metric", "method", "driver", "depth", "age")
metrics <- new("cohort_effects.tsv")
quantities <- setdiff(names(metrics), c(terms, "n_trials"))
limits <- setNames(as.list(rep(0, length(quantities))), quantities)
compare_tables("29v20d_fits", metrics, replay("k36_side_visibility_effects.tsv"),
               terms, quantities, atol = 1e-9, rtol = 1e-10, thresholds = limits)
samples <- new("cohort_samples.tsv.gz")
pairs <- c(terms, "run", "trial")
older <- replay("k36_side_visibility_samples.tsv.gz")
compare_tables("29v20d_scores", samples, older, pairs, "score", atol = 1e-9)
signs <- merge(samples, older, by = pairs, suffixes = c("_R", "_source"))[
    sign(score_R) != sign(score_source)]
none <- unique(checks[total == available, .(run, method)])
stopifnot(nrow(none) == 1L, all(signs$run == none$run), all(signs$method == none$method),
          all(signs$depth == "thin_minus_observed"), all(abs(signs$score_R) < 1e-9),
          all(abs(signs$score_source) < 1e-9))
write_precise(signs, file.path(audit, "zero_differences.tsv"))
cat(nrow(signs), "sample sign discrepancies only at exact no-change\n")

# The earlier 29ps18 expected-share calculation provides an independent
# check of the observed complete pairs in this same reduced cohort.
prior_shares <- record("29_position/tables/reference", "first_collection_mask_shares_effects.tsv")[
  scheme == "complete" & subset == "all" & method %in% c("hard","full","full_minus_hard")]
local <- metrics[driver == "usual" & metric == "share" & depth == "observed"]
cols <- c("method", "region", "age", "estimate")
compare_tables("29v20d_shares", local[, ..cols], prior_shares[, ..cols],
               c("method", "region", "age"), "estimate", 1e-9, thresholds = list(estimate = 0))
overlap <- old("mask_subset_effects.tsv")[region != "center"]
setnames(overlap, c("measurement","reference"), c("metric","method"))
overlap[, depth := sub("recorded", "observed", depth)]
common <- metrics[!(driver == "rank_minus_usual" & depth == "thin_minus_observed")]
compare_tables("29v20d_subset", common, overlap, terms, quantities, atol = 1e-9, rtol = 1e-10, thresholds = limits)
added <- new("thinning_by_rank.tsv")
print(added[, .(n = .N, negative = sum(high < 0), positive = sum(low > 0),
                 largest_abs = max(abs(estimate))), by = .(age, metric)])
