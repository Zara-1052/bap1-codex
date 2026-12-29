# 01_measurements/section_01b_common_cpg.R
# Which CpGs have a measurement in every pool at both ages?
# Unit: a plus-strand mm10 CpG cytosine, DNA library and modification.
# Inputs: BSgenome mm10 and the 32 tracks identified in section 01a.
# Outputs: 01_measurements/sites/chr*.rds and tables/cg_completeness.tsv.
# Working directory: research/R
# Rscript 01_measurements/section_01b_common_cpg.R

suppressPackageStartupMessages(library(BSgenome.Mmusculus.UCSC.mm10))
source("shared/formats.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
tables <- "01_measurements/tables"
sites <- "01_measurements/sites"
dir.create(sites, recursive = TRUE, showWarnings = FALSE)
libraries <- readRDS(file.path(tables, "library_qc.rds"))
autosomes <- paste0("chr", 1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))

# 1. Start from the reference sequence, including CpGs missing in every
# library. A match begins at a one-based C. BigWig starts are zero-based.
reference_cpg <- function(chrom) {
  sequence <- Mmusculus[[chrom]]
  hits <- Biostrings::matchPattern("CG", sequence, fixed = TRUE)
  as.integer(start(hits) - 1L)
}

# 2. Keep a true zero distinct from an unobserved CpG. BigWigs store single
# precision, but every observed fraction was reported in thousandths.
align_calls <- function(path, chrom, pos) {
  calls <- read_bigwig(path, chrom)
  stopifnot(attr(calls, "chrom_length") == seqlengths(Mmusculus)[chrom])
  row <- match(calls$start, pos)
  milli <- calls$value * 1000
  invalid <- is.na(row) | calls$end - calls$start != 1L |
    c(FALSE, diff(calls$start) <= 0) | !is.finite(milli) | milli < 0 |
    milli > 1000 | abs(milli - round(milli)) >= 0.0001
  if (any(invalid)) {
    print(calls[which(invalid)[1], ])
    stop("Invalid call in ", path, " on ", chrom)
  }
  fraction <- rep(NA_integer_, length(pos))
  fraction[row] <- as.integer(round(milli))
  fraction
}

# 3. The two reported modifications use the same sites within a library.
# Allow one thousandth of rounding when checking the sum. Only the final
# 'common' mask requires complete support across libraries.
measure_cpg <- function(chrom) {
  pos <- reference_cpg(chrom)
  rates <- array(NA_integer_, dim = c(length(pos), nrow(libraries), 2L),
                 dimnames = list(NULL, libraries$sample_id, c("mc", "hmc")))
  for (j in seq_len(nrow(libraries))) {
    m <- align_calls(file.path(repos, libraries$mc[j]), chrom, pos)
    h <- align_calls(file.path(repos, libraries$hmc[j]), chrom, pos)
    bad <- which(xor(is.na(m), is.na(h)) | m + h > 1001L)
    if (length(bad)) stop(libraries$sample_id[j], " inconsistent 5mC and 5hmC at ", chrom, " ", pos[bad[1]])
    rates[, j, "mc"] <- m
    rates[, j, "hmc"] <- h
  }
  common <- complete.cases(rates[, , "mc"])
  saveRDS(list(pos = pos, milli = rates, common = common),
          file.path(sites, paste0(chrom, ".rds")), compress = "gzip")
  cat(sprintf("%s   %d of %d reference CpGs in all libraries\n", chrom, sum(common), length(pos)))
  data.frame(chrom, sample_id = libraries$sample_id, n_reference = length(pos),
             n_calls = colSums(!is.na(rates[, , "mc"])),
             mean_mc = colMeans(rates[, , "mc"], na.rm = TRUE) / 1000,
             mean_hmc = colMeans(rates[, , "hmc"], na.rm = TRUE) / 1000,
             n_complete = sum(common),
             common_mc = colMeans(rates[common, , "mc"]) / 1000,
             common_hmc = colMeans(rates[common, , "hmc"]) / 1000)
}

# 4. Inspect one position. Rows use the same library order as section 01a.
# Columns are fractions before multiplication by 100 for percentage points.
chr19_qc <- measure_cpg("chr19")
chr19 <- readRDS(file.path(sites, "chr19.rds"))
site <- which(chr19$common)[1]
cat("First common cytosine on chr19 at zero-based position", chr19$pos[site], "\n")
print(chr19$milli[site, , ] / 1000)

# 5. Each chromosome is independent of the next. Use workers = 1 for an
# interactive serial run. Reuse the chr19 result from the preceding block.
by_chromosome <- parallel::mclapply(autosomes[1:18], measure_cpg, mc.cores = workers,
                                    mc.preschedule = FALSE)
failed <- which(!vapply(by_chromosome, is.data.frame, TRUE))
if (length(failed)) stop("Chromosome failure ", autosomes[failed[1]], " ", by_chromosome[[failed[1]]])
support <- do.call(rbind, c(by_chromosome, list(chr19_qc)))
once <- support[!duplicated(support$chrom), ]
cat(sprintf("%d of %d CpGs (%.2f%%) common across 16 libraries\n",
            sum(once$n_complete), sum(once$n_reference), 100 * sum(once$n_complete) / sum(once$n_reference)))
data.table::fwrite(support, file.path(tables, "cg_completeness.tsv"), sep = "\t")
cat("Saved", nrow(support), "chromosome and library summaries in", tables, "\n")
