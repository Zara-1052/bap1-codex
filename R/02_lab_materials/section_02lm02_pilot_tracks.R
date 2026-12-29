# 02_lab_materials/section_02lm02_pilot_tracks.R
# Which pilot assays have a readable signal, and which have a control?
# Unit: one normalized BigWig, with one fixed 1 Mb test window.
# Inputs: 02a CTCF assignments and the lab normalization directory.
# Outputs: pilot_tracks.tsv, coverage and the first track's native runs.
# Working directory: research/R
# Rscript 02_lab_materials/section_02lm02_pilot_tracks.R

suppressPackageStartupMessages({
    library(dplyr)
    library(rtracklayer)
    library(BSgenome.Mmusculus.UCSC.mm10)
})
source("shared/precision.R")
out <- "02_lab_materials/tables"
norm <- Sys.getenv("LAB_NORM", "/media/rs_256/normalization")
tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
autosomes <- paste0("chr", 1:19)
mm10 <- GenomeInfoDb::seqlengths(Mmusculus)[autosomes]
lower <- 10000000L
upper <- 11000000L
# BED [lower, upper) is [lower+1, upper] in GRanges.
query <- GenomicRanges::GRanges("chr1", IRanges::IRanges(lower + 1L, upper))

# 1. A technical preparation is a stratum, not another genotype.
# Read the 2025 treatment labels separately from the 2026 submission.
ctcf <- tracks %>% dplyr::filter(mark == "ctcf") %>%
    transmute(group = "ctcf", path = file.path(norm, relative), batch, condition)
print(dplyr::count(ctcf, batch, condition))
inhibition_files <- Sys.glob(file.path(norm, "sorted_2508*_*norm_rnorm.bw"))
inhibition_files <- sort(inhibition_files[grepl("_noRx_|_PRC1inhibit_", basename(inhibition_files))],
                         method = "radix")
dnmt_files <- sort(Sys.glob(file.path(norm, "*Bap1*DNMT3A*.bw")), method = "radix")
pilots <- bind_rows(dplyr::select(ctcf, group, path),
                    data.frame(group = "inhibition", path = inhibition_files),
                    data.frame(group = "DNMT3A", path = dnmt_files))
if (anyDuplicated(pilots$path)) { print(dplyr::filter(pilots, duplicated(path))); stop("Duplicated pilot") }
print(dplyr::count(pilots, group))

# 2. Decode the original runs and clip both boundaries explicitly.
# A missing position has no weight. A stored zero has its full weight.
window_runs <- function(path) {
    signal <- rtracklayer::BigWigFile(path)
    sizes <- GenomeInfoDb::seqlengths(signal)[autosomes]
    bad <- is.na(sizes) | sizes != mm10
    if (any(bad)) { print(data.frame(sizes, mm10)[bad, ]); stop("Wrong reference for ", path) }
    intervals <- rtracklayer::import(signal, which = query, as = "GRanges")
    runs <- data.frame(start0 = BiocGenerics::start(intervals) - 1L,
                       end0 = BiocGenerics::end(intervals), value = intervals$score) %>%
        mutate(covered = pmin(end0, upper) - pmax(start0, lower))
    if (!nrow(runs) || any(runs$covered <= 0) || anyNA(runs$value) ||
        any(head(runs$end0, -1) > tail(runs$start0, -1))) {
        print(head(runs)); stop("Check interval support for ", path)
    }
    runs
}
example <- window_runs(ctcf$path[1])
print(head(example))
cat("First CTCF track, mean over covered bases", weighted.mean(example$value, example$covered), "\n")
write_precise(example, file.path(out, "example_runs.tsv.gz"))

# 3. This value checks access and coordinate handling. There is no
# matched DNMT3A pair here from which to calculate mutant minus control.
coverage <- lapply(pilots$path, function(path) {
    r <- window_runs(path)
    data.frame(path, bytes = file.size(path), sha256 = digest::digest(file = path, algo = "sha256"),
        bases = sum(r$covered), uncovered = upper - lower - sum(r$covered),
        zero_bases = sum(r$covered[r$value == 0]), chr1_10_11Mb = sum(r$value * r$covered) / sum(r$covered))
}) %>% bind_rows()
results <- left_join(pilots, coverage, by = "path", relationship = "one-to-one")
print(results %>% dplyr::select(group, bases, uncovered, zero_bases, chr1_10_11Mb))
write_precise(results, file.path(out, "pilot_coverage.tsv"))
write_precise(dplyr::select(results, group, path, bytes, sha256, chr1_10_11Mb), file.path(out, "pilot_tracks.tsv"))
cat("Saved", nrow(results), "pilot identities and means under", out, "\n")
