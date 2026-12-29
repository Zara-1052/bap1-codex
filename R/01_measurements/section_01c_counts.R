# 01_measurements/section_01c_counts.R
# Can the integer counts recover the old fraction tracks site by site?
# Unit: mm10 autosomal CpG and one pooled DNA library.
# Inputs: DUET quant exports (.tsv.gz and .tbi) and sections 01a–b.
# Outputs: 01_measurements/counts/{P12,adult}/chr*.rds and tables containing
# counts_P12_by_chr, adult comparisons_by_chr, aligned and fraction_mismatch.
# Working directory: research/R
# Rscript 01_measurements/section_01c_counts.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
tables <- "01_measurements/tables"
counts <- "01_measurements/counts"
sites <- "01_measurements/sites"
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
libraries <- readRDS(file.path(tables, "library_qc.rds"))
fields <- c("num_mC", "num_hmC", "num_modC", "num_C", "num_total")
chromosomes <- paste0("chr", 1:19)
header <- "# Chrom Start num_modC num_mC num_hmC num_C num_total strand"
tabix <- Sys.getenv("TABIX", "/data2/codex/work/environments/mariner_env/bin/tabix")

# 1. The adult export came from a different run of the upstream pipeline
# than the gene analysis. Link by library name. Never infer identity from
# the numerical similarity of aggregate percentages.
files <- file.path(repos, ifelse(libraries$stage == "P12", "bigwig/quant_CG", "quant_CG_adult"),
                   paste0(libraries$sample_id, ".genome.modc_quant.tsv.gz"))
names(files) <- libraries$sample_id
export <- jsonlite::read_json("../manifests/adult_quant_command.json", simplifyVector = TRUE)
stopifnot(export$modality_version == "1.0.0",
          setequal(basename(export$output_files), basename(files[libraries$stage == "adult"])))
source_record <- function(id) {
  path <- unname(files[id])
  connection <- gzfile(path, "rt")
  on.exit(close(connection))
  if (readLines(connection, n = 1) != header) stop("Unexpected columns in ", path)
  data.frame(sample_id = id, path, size = file.size(path),
             sha256 = digest::digest(path, file = TRUE, algo = "sha256"),
             tabix_sha256 = digest::digest(paste0(path, ".tbi"), file = TRUE, algo = "sha256"))
}
sources <- rbindlist(lapply(libraries$sample_id, source_record))
fwrite(sources, file.path(tables, "count_sources.tsv"), sep = "\t")
for (stage in c("P12", "adult")) dir.create(file.path(counts, stage), recursive = TRUE, showWarnings = FALSE)

# 2. Tabix decompresses a contig at a time. Keep the original one-based
# position visible until the match to the zero-based grid. A row with
# num_total > 0 can still have no classified or unmodified cytosine.
read_counts <- function(path, contig) {
  calls <- fread(cmd = paste(shQuote(tabix), shQuote(path), shQuote(contig)),
                 sep = "\t", header = FALSE, col.names = strsplit(sub("^# ", "", header), " ")[[1]],
                 colClasses = c("character", rep("integer", 6L), "character"))
  bad <- calls[Chrom != contig | strand != "." | Start < 1L | num_mC < 0L | num_hmC < 0L |
                 num_C < 0L | num_modC < num_mC + num_hmC | num_total < num_modC + num_C]
  if (nrow(bad)) {
    print(bad[1])
    stop(path, " invalid counts")
  }
  if (is.unsorted(calls$Start, strictly = TRUE) || anyNA(calls)) stop("Ordering or missing values in ", path)
  calls
}
example <- read_counts(files[1], "19")
print(example[1:5, .(Start, pos = Start - 1L, num_mC, num_hmC, untyped = num_modC - num_mC - num_hmC,
                       denominator = num_modC + num_C, num_total)])

# 3. Compare the old and new releases on exactly the same cytosines.
# Rounding to the nearest thousandth permits 0.0005. The archived audit
# included another 0.000001 for floating representation of the tracks.
compare_library <- function(raw, old, pos, chrom, id, n_rows, stage) {
  m <- raw[, "num_mC"]
  h <- raw[, "num_hmC"]
  s <- raw[, "num_modC"]
  u <- raw[, "num_C"]
  total <- raw[, "num_total"]
  depth <- s + u
  covered <- depth > 0L
  observed <- !is.na(old[, "mc"])
  overlap <- covered & observed
  before <- old[overlap, ] / 1000
  after <- cbind(m, h)[overlap, ] / depth[overlap]
  error <- abs(before - after)
  disagreement <- error[, 1] > .000501 | error[, 2] > .000501
  changed <- xor(observed, covered)
  changed[overlap] <- disagreement
  totals <- data.frame(mc = sum(m), hmc = sum(h), mod = sum(s), unmodified = sum(u),
                       unknown = sum(s - m - h), other = sum(total - depth), total = sum(total))
  if (stage == "P12") {
    if (any(changed)) stop("Unexpected P12 discrepancy ", id, " ", chrom, " ", pos[which(changed)[1]])
    return(list(qc = data.frame(chrom, sample_id = id, reference_cgs = length(pos), n_rows,
       n_covered = sum(covered), n_min10 = sum(depth >= 10), max_rounding = max(error),
       totals, max_depth = max(total))))
  }
  qc <- data.frame(chrom, sample_id = id, n_ref = length(pos), n_recorded = n_rows,
    n_old = sum(observed), n_new = sum(covered), n_both = sum(overlap),
    new_only = sum(covered & !observed), old_only = sum(observed & !covered),
    either_fraction = sum(disagreement), mc_disagree = sum(error[, 1] > .000501),
    hmc_disagree = sum(error[, 2] > .000501), mc_max = max(error[, 1]), hmc_max = max(error[, 2]),
    depth1_count_only = sum(covered & !observed & depth == 1), totals,
    mc_mad = mean(error[, 1]), hmc_mad = mean(error[, 2]),
    r_mc = cor(before[, 1], after[, 1]), r_hmc = cor(before[, 2], after[, 2]))
  # Preserve the historical sentinel only in the discrepancy export.
  old[is.na(old)] <- -1L
  differences <- data.frame(raw[changed, , drop = FALSE], old_milli_mc = old[changed, 1],
     old_milli_hmc = old[changed, 2], pos = pos[changed], chrom = rep(chrom, sum(changed)),
     sample_id = rep(id, sum(changed)))
  list(qc = qc, differences = differences)
}

# 4. Align all five count channels by position, retaining empty positions
# as zero counts. These arrays are the inputs for regional and site models.
align_counts <- function(chrom) {
  site <- readRDS(file.path(sites, paste0(chrom, ".rds")))
  summary <- list()
  for (stage in c("P12", "adult")) {
    ids <- libraries$sample_id[libraries$stage == stage]
    raw <- array(0L, c(length(site$pos), length(ids), length(fields)),
                 dimnames = list(NULL, ids, fields))
    comparisons <- list()
    for (id in ids) {
      calls <- read_counts(files[id], sub("chr", "", chrom))
      index <- match(calls$Start - 1L, site$pos)
      if (anyNA(index)) stop(id, " ", chrom, " non-CpG at ", calls$Start[which(is.na(index))[1]])
      raw[index, id, ] <- as.matrix(calls[, ..fields])
      comparisons[[id]] <- compare_library(raw[, id, ], site$milli[, id, ], site$pos,
                                             chrom, id, nrow(calls), stage)
    }
    saveRDS(raw, file.path(counts, stage, paste0(chrom, ".rds")))
    summary[[stage]] <- rbindlist(lapply(comparisons, "[[", "qc"))
  }
  summary$changes <- rbindlist(lapply(comparisons, "[[", "differences"))

  # 5. Compare mutant minus control before and after changing adult release
  # and precision. Fixed membership separates a change of fractions from
  # a loss of common coverage. Each pool contributes equally.
  depth <- raw[, , "num_modC"] + raw[, , "num_C"]
  complete <- rowSums(depth > 0L) == ncol(depth)
  shared <- site$common & complete
  groups <- libraries$condition[match(ids, libraries$sample_id)]
  shift <- function(field, track) {
    change <- raw[shared, , field] / depth[shared, ] - site$milli[shared, ids, track] / 1000
    100 * (rowMeans(change[, groups == "mutant"]) - rowMeans(change[, groups == "control"]))
  }
  dm <- shift("num_mC", "mc")
  dh <- shift("num_hmC", "hmc")
  summary$aligned <- data.frame(chrom, grid = length(site$pos), old_all = sum(site$common),
    adult_new = sum(complete), both = sum(shared), absent_adult_new = sum(site$common & !complete),
    mc_shift_sum = sum(dm), hmc_shift_sum = sum(dh), mc_abs_sum = sum(abs(dm)),
    hmc_abs_sum = sum(abs(dh)), mc_shift_gt_1 = sum(abs(dm) > 1), hmc_shift_gt_1 = sum(abs(dh) > 1))
  cat(chrom, sum(shared), "shared. Changed adult library-site records", nrow(summary$changes), "\n")
  summary
}
blocks <- parallel::mclapply(chromosomes, align_counts, mc.cores = workers, mc.preschedule = FALSE)
failed <- which(!vapply(blocks, is.list, TRUE))
if (length(failed)) stop(chromosomes[failed[1]], " ", blocks[[failed[1]]])
early <- rbindlist(lapply(blocks, "[[", "P12"))
adult <- rbindlist(lapply(blocks, "[[", "adult"))
changes <- rbindlist(lapply(blocks, "[[", "changes"))
aligned <- rbindlist(lapply(blocks, "[[", "aligned"))
stopifnot(adult[, sum(either_fraction + new_only + old_only)] == nrow(changes))
print(adult[, .(old_only = sum(old_only), new_only = sum(new_only),
                fraction_discrepancies = sum(either_fraction)), by = sample_id])
print(aligned[, .(common = sum(both), lost = sum(absent_adult_new))])

# 6. Genome-wide percentages weight reads by pooling counts first. The
# vendor's autosomal numbers provide a check on the denominator choice.
pool_totals <- function(qc, omit, stage) {
  keys <- setdiff(names(qc), c("sample_id", "chrom", omit))
  t <- qc[, lapply(.SD, sum), by = sample_id, .SDcols = keys]
  info <- libraries[match(t$sample_id, libraries$sample_id), ]
  marks <- c(mc = "mc", hmc = "hmc", mod = "modc")
  if (stage == "P12") marks <- c(marks, unmodified = "c")
  for (mark in names(marks)) {
    pct <- 100 * t[[mark]] / (t$mod + t$unmodified)
    vendor <- info[[paste0("modality_summary_cg_autosomes_", marks[mark])]]
    t[[paste0(mark, "_pct")]] <- pct
    t[[paste0(mark, "_vendor")]] <- vendor
    t[[paste0(mark, "_diff")]] <- pct - vendor
  }
  t[["unknown_pct"]] <- 100 * t$unknown / (t$mod + t$unmodified)
  t
}
p12_totals <- pool_totals(early, c("max_depth", "max_rounding"), "P12")
adult_totals <- pool_totals(adult, c("mc_max", "hmc_max", "mc_mad", "hmc_mad", "r_mc", "r_hmc"), "adult")
print(adult_totals[, .(sample_id, mc_diff, hmc_diff, unknown_pct)])
fwrite(early, file.path(tables, "counts_P12_by_chr.tsv"), sep = "\t")
fwrite(p12_totals, file.path(tables, "counts_P12_summary.tsv"), sep = "\t")
fwrite(adult, file.path(tables, "comparisons_by_chr.tsv"), sep = "\t")
fwrite(adult_totals, file.path(tables, "summaries.tsv"), sep = "\t")
fwrite(changes, file.path(tables, "fraction_mismatch.tsv.gz"), sep = "\t")
fwrite(aligned, file.path(tables, "aligned.tsv"), sep = "\t")
cat("Saved both releases' audit tables in", tables, "and 38 count arrays in", counts, "\n")
