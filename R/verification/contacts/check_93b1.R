# Rscript verification/contacts/check_93b1.R
# Keys and assignments exact. A 5e-12 point bound allows for differences in
# the order of percentage scaling and summing hundreds of dyads. For the
# double cumulative version require 1e-12 versus its own unrounded release.
source("verification/contacts/compare.R")
source("shared/formats.R")
v <- "verification/contacts"
out <- "93_rechecks/tables/sites"
source <- "../reviews/opus_audit/astra_unreviewed"
study <- "../investigations/inside_genes/results"
read_new <- function(f) fread(file.path(out, f))
read_old <- function(f) fread(file.path(source, "results", f))
checks <- list()
spot <- c("chr18", "chr19")
windows <- read_new("window_sites.tsv.gz")
moved <- read_new("shifted_changes.tsv")
shifted <- rbind(windows[chrom %in% spot][!moved[change_after_shift == "removed"],
                  on = .(chrom, landmark, position)],
                 moved[change_after_shift == "added", .(landmark, chrom, position)])
for (key in c("window", "shifted", "block")) {
  x <- switch(key, window = windows, shifted = shifted, block = read_new("block_sites.tsv.gz"))
  ref <- fread(file.path(v, paste0("93b1_", key, "_ids.tsv.gz")))
  checks[[key]] <- check_columns(x, ref, paste(key, "genomic memberships"), keys = names(ref))
}

# Compare means for every measured region, preserving the unobserved cells.
direct <- read_new("window_means.tsv.gz")
cumulative <- read_new("window_cumulative.tsv.gz")
blocks <- read_new("block_means.tsv.gz")
baseline <- as.data.table(read_parquet(file.path(study, "four_dna.parquet")))[scope == "window"]
block_base <- as.data.table(read_parquet(file.path(study, "dna.parquet")))[chrom %in% spot]
forms <- c("T", "M", "H")
values <- unlist(lapply(forms, function(f) paste0(f, 0:15)))
checks$direct <- check_columns(direct, baseline, "direct means", c("chrom", "landmark"),
                               c("n", values), tolerance = 5e-12, exact = "n")
checks$inside <- check_columns(blocks, block_base, "block means including empty",
                               c("id", "chrom", "block"), c("n", values), tolerance = 5e-12, exact = "n")
write_precise(blocks[n == 0], file.path(v, "93b1_empty_blocks.tsv"))

prefix <- fread(file.path(source, "verify/results/four_dna_windows_L2_all.tsv.gz"))
checks$cumulative <- check_columns(cumulative, prefix, "cumulative means",
                                    c("landmark", "chrom"), tolerance = 1e-12, exact = "n")
log <- readLines(file.path(source, "verify/logs/v_four_dna_L2_all.log"))
counts <- fread(text = paste(grep("^chr", log, value = TRUE), collapse = "\n"),
                header = FALSE, col.names = c("chrom", "landmarks", "common"))
checks$counts <- check_columns(read_new("support.tsv"), counts, "autosome support", "chrom")
old_max <- as.numeric(sub("^.*means .*: ([^ ]+) .*", "\\1", grep("^max abs diff", log, value = TRUE)))
prior <- baseline[match(cumulative$landmark, landmark)]
gap <- abs(as.matrix(cumulative[, ..values]) - as.matrix(prior[, ..values]))
worst <- which(gap == max(gap), arr.ind = TRUE)[1, ]
largest <- data.frame(landmark = cumulative$landmark[worst[1]], column = values[worst[2]],
                      cumulative_max = max(gap), archived = old_max)
print(largest)
stopifnot(abs(largest$cumulative_max - old_max) < 1e-12)
write_precise(largest, file.path(v, "93b1_cumulative.tsv"))

# The original two-chromosome experiments saved maximum residuals for
# each region and mark, including the alternative shift on both chromosomes.
residuals <- function(actual, reference, is_block = FALSE) {
  key <- if (is_block) c("id", "block") else c("landmark", "chrom")
  stored <- reference[actual, on = key]
  ans <- actual[, ..key]
  ans[, `:=`(n_mine = actual$n, n_ref = stored$n)]
  for (f in forms) {
    col <- paste0(f, 0:15)
    error <- abs(as.matrix(actual[, ..col]) - as.matrix(stored[, ..col]))
    ans[[paste0(if (is_block) "d" else "maxdiff", f)]] <- apply(error, 1, max)
  }
  ans
}
block_diff <- residuals(blocks[n > 0], block_base, TRUE)
checks$spot_block <- check_columns(block_diff, read_old("inside_genes_L2.tsv"), "block residuals",
  c("id", "block"), tolerance = 5e-12, exact = c("n_mine", "n_ref"))
shift_diff <- rbindlist(list(pos_as_is = residuals(direct[chrom %in% spot], baseline),
                             pos_minus1 = residuals(read_new("window_shifted.tsv.gz"), baseline)),
                        idcol = "shift")
checks$spot <- check_columns(shift_diff, read_old("four_dna_L2.tsv"), "both position conventions",
  c("landmark", "chrom", "shift"), tolerance = 5e-12, exact = c("n_mine", "n_ref"))
print(shift_diff[, .(windows = .N, altered_counts = sum(n_mine != n_ref),
                     close = sum(pmax(maxdiffT, maxdiffM, maxdiffH) < 1e-6)), by = shift])
write_precise(shift_diff, file.path(v, "93b1_shifts.tsv"))
write_comparisons(checks, "93b1.tsv")
