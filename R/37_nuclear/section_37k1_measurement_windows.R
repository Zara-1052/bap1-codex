# 37_nuclear/section_37k1_measurement_windows.R
# Which independent loci can be measured in all local and external profiles?
# Unit  one original published interval or a 1,001 bp window at an external center
# Inputs  37b panels, 41e Frank centers, 42b atlas anchors and chapter 03 loci
# Outputs  37_nuclear/tables/{requests,lab_windows}.rds
# Working directory  research/R. Rscript 37_nuclear/section_37k1_measurement_windows.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/external_sites.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
regions <- "03_regions/tables"
source_panels <- c("enh", "gene", "ac", "etv_ac", "hgd", "lab")
developing <- c(lineage = "42_lineage/tables/anchors.rds", frank = "41_development/tables/frank/anchors.rds")
fai <- fread("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
sizes <- setNames(fai$V2, fai$V1)
autosomes <- paste0("chr", 1:19)

# 37k1.1  Preserve input row numbers before excluding sex chromosomes -------
# The first group uses each interval at its original width. A source index
# always counts from zero within its own source panel.
published <- rbindlist(lapply(source_panels, function(label) {
    x <- fread(file.path(out, paste0(label, "_loci.tsv.gz")))
    stopifnot(all(x$autosomal == (x$chrom %in% autosomes)))
    x[, source_index := .I - 1L]
    x[autosomal == TRUE, .(chrom, start, end, center, panel = label, source_index, clean)]
}))
print(published[, .(rows = .N, clean = sum(clean)), by = panel])
windows <- rbindlist(lapply(names(developing), function(label) {
    x <- readRDS(developing[[label]])
    data.table(around_center(x, 500L), center = x$center, panel = label,
               source_index = seq_len(nrow(x)) - 1L, clean = x$clean)
}))
requests <- rbind(published, windows)
requests[, width := end - start]
stopifnot(!anyDuplicated(requests, by = c("panel", "source_index")), all(requests$width > 0),
          all(requests$start >= 0), all(requests$end <= sizes[requests$chrom]))
print(requests[, .(count = .N, min_bp = min(width), max_bp = max(width)), by = panel])
saveRDS(requests, file.path(out, "requests.rds"))

# 37k1.2  Distinguish a nearby gene start from a start inside a domain -----
# The annotation here includes all gene types. The separate coding-body
# test requires an overlapping protein-coding span.
lookup <- function(name) fread(file.path(regions, paste0(name, ".tsv.gz")))
genes <- lookup("all_genes")
lab <- copy(requests[panel %in% source_panels])
lab[, tss_dist := distance_to_tss(lab, genes)]
lab[, tss_inside := overlaps_bed(lab, genes[, .(chrom, start = tss, end = tss + 1L)])]
lab[, coding_body := overlaps_bed(lab, genes[gene_type == "protein_coding"])]
lab[, cgi := overlaps_bed(lab, lookup("islands"))]
lab[, in_atac := overlaps_bed(lab, lookup("atac"))]
lab[, in_ub := overlaps_bed(lab, lookup("ub"))]
print(lab[1])
saveRDS(lab, file.path(out, "lab_windows.rds"))
cat("Saved public contact windows and developmental requests in", out, "\n")
