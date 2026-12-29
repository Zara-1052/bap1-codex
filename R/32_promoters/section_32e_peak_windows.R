# 32_promoters/section_32e_peak_windows.R
# Which histone and accessibility peaks can be assigned to a contact bin?
# Unit  one autosomal DiffBind peak with separate full and summit coordinates
# Inputs  31a workbook rows, the adult Ring1B workbook, 31b PC1 inputs and BED masks
# Outputs  32_promoters/tables/peaks/*.rds, contact_mask.rds, peak_source.tsv
# Working directory  research/R. Rscript 32_promoters/section_32e_peak_windows.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(readxl) })
source("shared/precision.R")
source("32_promoters/contact_intervals.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
cool <- file.path(lab, "hic/cool")
papers <- file.path(cool, "paper/reference")
source_dir <- file.path(cool, "cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind")
out <- "32_promoters/tables"
dir.create(file.path(out, "peaks"), recursive = TRUE, showWarnings = FALSE)
assays <- c(K119ub = "H2AK119ub", K27me3 = "H3K27me3", K27ac = "H3K27ac", ATAC = "ATAC", Ring1B = "Ring1B")
mask <- contact_mask(mariner)
saveRDS(mask, file.path(out, "contact_mask.rds"))

# 32e.1  Check identity of the paper copies before reusing 31a and 31b ----
# The primary table includes nonsignificant peaks. The mask is tested
# against the entire peak, independently of where its summit falls.
same_inputs <- function(used, source) {
    hashes <- vapply(c(used, source), function(f) digest::digest(file = f, algo = "sha256"), "")
    if (hashes[1] != hashes[2]) stop("Changed source file ", source)
    data.table(path = source, compared = used, bytes = file.size(source), sha256 = hashes[1])
}
peaks <- readRDS("31_panels/tables/paper_peaks.rds")
ring <- read_xlsx(file.path(source_dir, "adult_Ring1B_annotated.xlsx"), sheet = "adult_Ring1B_annotated", range = cell_cols("A:N"))
ring$FDR <- as.numeric(ring$FDR)
peaks$adult$Ring1B <- as.data.table(ring)[Peak_Chr %in% autosomes]
files <- list()
for (age in c("P13", "adult")) {
    name <- paste0(age, "_compartments.txt")
    files[[age]] <- same_inputs(file.path(papers, "homer", name), file.path(lab, "hic/Homer_ref", name))
}

# 32e.2  Convert only the left edge of the inclusive full peak --------------
# Reproduce the historical summit midpoint after changing to half-open
# coordinates, using the annotated window and its own two endpoints.
summary <- list()
for (age in c("adult", "P12")) {
    for (key in intersect(names(assays), names(peaks[[age]]))) {
        label <- paste(age, assays[[key]], sep = "_")
        name <- paste0(label, "_annotated.xlsx")
        files[[label]] <- same_inputs(file.path(papers, "diffbind/fullpeak_diffbind", name), file.path(source_dir, name))
        v <- peaks[[age]][[key]]
        d <- v[, .(summit_s = start, summit_e = end, chrom = Peak_Chr, start = Peak_Start - 1L, end = Peak_End,
                   Conc_mut, Conc_ctrl, Fold, FDR)]
        d[, mid := as.integer((summit_s - 1L + summit_e) %/% 2L)]
        d[, clean := !overlaps_bed(d, mask)]
        rho <- cor(d$Fold, d$Conc_mut - d$Conc_ctrl, method = "spearman")
        stopifnot(!anyNA(d), all(d$end > d$start), rho > .9)
        if (label == "adult_H2AK119ub") print(d[1:3])
        summary[[label]] <- data.table(assay = label, tested = nrow(d), clean = sum(d$clean), rho)
        saveRDS(d, file.path(out, "peaks", paste0(label, ".rds")))
    }
}
print(rbindlist(summary))
write_precise(rbindlist(summary), file.path(out, "peak_windows.tsv"))
fwrite(rbindlist(files), file.path(out, "peak_source.tsv"), sep = "\t")
cat("Saved", length(summary), "complete mark tables and the combined mask in", out, "\n")
