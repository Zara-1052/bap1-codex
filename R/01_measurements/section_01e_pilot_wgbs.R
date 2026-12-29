# 01_measurements/section_01e_pilot_wgbs.R
# How many shallow WGBS observations refer to an mm10 CpG on either strand?
# Unit: a Bismark coverage record, then a dyad in a single pilot animal.
# Inputs: four original coverage files and section 01b's reference positions.
# Outputs: 01_measurements/wgbs/chr*.rds and tables/wgbs_*.tsv[.gz]
# Working directory: research/R
# Rscript 01_measurements/section_01e_pilot_wgbs.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
repo <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
coverage <- file.path(repo, "mariner_hi-c/biomodal/qc-compare/wgbs/bismark/methylation_calls/methylation_coverage")
ids <- c("ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391")
tables <- "01_measurements/tables"
out <- "01_measurements/wgbs"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
autosomes <- paste0("chr", 1:19)

# 1. The percentage column provides a check on which count represents
# modification. Bismark coverage uses a single one-based position per row.
read_pilot <- function(id) {
  path <- Sys.glob(file.path(coverage, paste0("Bap1_Math1_", id, "_*.deduplicated.bismark.cov.gz")))
  if (length(path) != 1L) stop("Ambiguous file for ", id)
  x <- fread(path, header = FALSE, col.names = c("chrom", "start", "end", "percent", "m", "u"))
  bad <- x[start != end | m + u <= 0 | abs(100 * m / (m + u) - percent) > 1e-8 + 1e-5 * abs(percent)]
  if (nrow(bad)) {
    print(bad[1])
    stop(id, " inconsistent coverage columns")
  }
  meta <- data.frame(sample_id = id, file = path, bytes = file.size(path),
                     sha256 = digest::digest(path, file = TRUE, algo = "sha256"), n_rows = nrow(x))
  list(meta = meta, calls = x[chrom %in% autosomes])
}
pilots <- setNames(lapply(ids, read_pilot), ids)
files <- rbindlist(lapply(pilots, "[[", "meta"))
print(files[, .(sample_id, n_rows)])
print(head(pilots[[1]]$calls))

# 2. A plus-strand C and a minus-strand C aligned to the following G both
# count toward the same dyad. Preserve each excluded record for inspection.
pilot_dyads <- function(x, pos, id, chr) {
  called <- x$start - 1L
  k <- findInterval(called, pos)
  distance <- called - pos[pmax(1L, k)]
  keep <- k > 0L & distance %in% 0:1
  if (mean(keep) < .99) stop(id, " ", chr, " more than 1% off reference")
  omitted <- copy(x[!keep])
  omitted[, sample_id := id]
  sums <- rowsum(as.matrix(x[keep, .(m, u)]), k[keep], reorder = FALSE)
  dyad <- matrix(0L, nrow = length(pos), ncol = 2L, dimnames = list(NULL, c("m", "u")))
  dyad[as.integer(rownames(sums)), ] <- sums
  depth <- rowSums(dyad)
  stopifnot(sum(dyad[, 1]) == sum(x$m[keep]), sum(dyad[, 2]) == sum(x$u[keep]))
  qc <- data.frame(sample_id = id, chrom = chr, n = length(called), omitted = sum(!keep),
    omitted_m = sum(omitted$m), omitted_u = sum(omitted$u),
    n_forward = sum(keep & distance == 0), n_reverse = sum(keep & distance == 1),
    n_dyads = sum(depth > 0), m = sum(dyad[, 1]), u = sum(dyad[, 2]),
    n_reads = sum(depth), maximum = max(depth))
  list(counts = dyad, dropped = omitted, qc = qc)
}

# 3. The original pilot stopped when >0.1% of calls missed the reference.
# Report where it would stop, alongside the final 1% rule and exact omissions.
records <- dropped <- list()
for (chr in autosomes) {
  pos <- readRDS(file.path("01_measurements/sites", paste0(chr, ".rds")))$pos
  counts <- array(0L, c(length(pos), length(ids), 2L), dimnames = list(NULL, ids, c("m", "u")))
  for (id in ids) {
    v <- pilot_dyads(pilots[[id]]$calls[chrom == chr], pos, id, chr)
    counts[, id, ] <- v$counts
    records[[paste(id, chr)]] <- v$qc
    dropped[[paste(id, chr)]] <- v$dropped
  }
  saveRDS(list(pos = pos, counts = counts), file.path(out, paste0(chr, ".rds")))
  cat(chr, sum(counts), "reads assigned to dyads\n")
}
qc <- rbindlist(records)
off_reference <- rbindlist(dropped)
stopifnot(qc[, sum(omitted)] == nrow(off_reference))
cutoffs <- qc[, .(sample_id, chrom, fraction_omitted = omitted/n, initial_stop = omitted/n > .001,
                  final_stop = omitted/n > .01)]
print(cutoffs[initial_stop == TRUE])
print(qc[, .(rows = sum(n), excluded = sum(omitted), dyads = sum(n_dyads)), by = sample_id])
fwrite(files, file.path(tables, "wgbs_samples.tsv"), sep = "\t")
fwrite(qc, file.path(tables, "wgbs_qc.tsv"), sep = "\t")
fwrite(off_reference, file.path(tables, "wgbs_off_reference.tsv.gz"), sep = "\t")
fwrite(cutoffs, file.path(tables, "wgbs_cutoffs.tsv"), sep = "\t")
cat("Saved shallow WGBS counts in", out, "and QC in", tables, "\n")
