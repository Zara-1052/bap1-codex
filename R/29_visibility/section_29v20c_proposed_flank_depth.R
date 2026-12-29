# 29_visibility/section_29v20c_proposed_flank_depth.R
# Can both early collections support the proposed equal-depth flank comparison?
# Unit    one planned H3K27me3 library, then one equal-depth count per flank, draw and mapping
# Inputs  29v03–05 paired spot files, 29w03 mask units and 29ps16 counts including the unpaired control
# Outputs 29_visibility/historical/flank_depth roster, draws, exact count hashes and support limits
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v20c_proposed_flank_depth.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_draws.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
trials <- 20L
seed <- 62903L
dest <- "29_visibility/historical/flank_depth"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
ref <- "29_position/tables/reference"
roster <- fread(file.path(ref, "available.tsv"))
prior <- fread(file.path(ref, "blocks_and_sides.tsv.gz"))[panel %in% c("left", "right")]
units <- fread(file.path(window_path, "mask_units.tsv.gz"))
windows <- fread(file.path(window_path, "mask_windows.tsv.gz"))

# 1. The original proposal required four controls and four mutants at
# each age. Mark absent mappings explicitly. A surviving unmatched P12
# control can test the counting code but cannot form the missing pair.
roster[, c("fixed_group", "within_group") := list(
  rep(c("early", "adult"), each = 8L), rep(1:8, 2L))]
roster[, old_position := .I]
stopifnot(identical(roster$stage, rep(c("P12", "adult"), each = 8L)),
          identical(roster$condition, rep(rep(c("ctrl", "mut"), each = 4L), 2L)),
          all(roster$rep == rep(1:4, 4L)), !anyDuplicated(roster$run))
roster[, role := fcase(!mapped, "absent", !both_conditions, "count only", default = "balanced")]
roster[, analysis_position := NA_integer_]
roster[role == "balanced", analysis_position := seq_len(.N)]
print(roster[, .(run, stage, condition, rep, collection, role, analysis_position)])
write_precise(roster, file.path(dest, "roster.tsv"))
eligible <- roster[mapped == TRUE]
depth <- min(eligible$hard, eligible$full)
if (!all(roster$mapped))
  cat("All-library target unknown. Minimum across", nrow(eligible), "available mappings is", depth, "\n")

# 2. A measured unit can consist of several genomic pieces. Each of
# these flanks must be one uninterrupted interval with its full width.
# Match by site, side and band before asking for any fragment counts.
fields <- c("panel", "region", "key")
segments <- windows[panel %in% c("left", "right")]
stopifnot(nrow(segments) == 4437L * 6L, !anyDuplicated(segments, by = fields),
          all(segments$end - segments$start == segments$bp),
          setequal(segments$chrom, paste0("chr", 1:19)))
lookup <- units[segments, on = fields, which = TRUE]
previous <- prior[segments, on = fields, which = TRUE]
stopifnot(!anyNA(lookup), !anyNA(previous), identical(segments$bp, units$bp[lookup]),
          identical(segments$chrom, units$chrom[lookup]), identical(segments$chrom, prior$chrom[previous]))
write_precise(segments, file.path(dest, "flanks.tsv.gz"))

# 3. Count every original midpoint first. The same 20 subsamples are
# applied to all overlapping flanks. The expected sum accounts for
# each overlap, so it is not an expected number of distinct fragments.
draw_flanks <- function(i) {
  run <- eligible$run[i]
  sample <- as.integer(sub("^SRR", "", run))
  pairs <- read_paired_spots(run)
  results <- list()
  for (reference in mask_labels) {
    hits <- midpoint_hits(pairs, reference, segments)
    available <- length(hits$ids)
    channel <- match(reference, mask_labels) - 1L
    stopifnot(available == eligible[[reference]][i])
    values <- thin_spots(hits, depth, c(seed, sample, channel), trials)
    old <- prior[[paste0(run, "_", reference)]][previous]
    if (!identical(values$observed, as.integer(old))) stop("Check original counts for ", run, " ", reference)
    checks <- values$checks
    checks[, c("run", "method", "available", "intervals", "expected_sum") :=
             list(run, reference, available, nrow(segments), as.double(sum(old)) * depth / available)]
    setnames(checks, c("used", "counts"), c("total", "selected_sum"))
    results[[reference]] <- list(counts = values$draws, checks = checks)
  }
  cat(run, "both mappings checked\n")
  results
}
fits <- parallel::mclapply(seq_len(nrow(eligible)), draw_flanks, mc.cores = workers, mc.preschedule = FALSE)
if (any(vapply(fits, inherits, TRUE, "try-error"))) stop("Inspect failed flank draws")
summaries <- draws <- list()
for (method in mask_labels) {
  counts <- array(0L, dim = c(nrow(segments), nrow(eligible), trials),
                  dimnames = list(NULL, eligible$run, seq_len(trials) - 1L))
  for (i in seq_len(nrow(eligible))) counts[,i,] <- fits[[i]][[method]]$counts
  draws[[method]] <- counts
  summaries[[method]] <- rbindlist(lapply(fits, function(x) x[[method]]$checks))
}
checks <- rbindlist(summaries)
stopifnot(all(is.finite(checks$expected_sum)), all(checks$total == depth))
print(checks[, .(draws = .N, mean_total = mean(selected_sum), expectation = mean(expected_sum)), by = method])
write_precise(checks, file.path(dest, "trial_counts.tsv"))
saveRDS(draws, file.path(dest, "flank_trials.rds"))
cat("Saved available-profile draw counts and source exclusions in", dest, "\n")
