source("verification/contacts/architecture.R")
source("shared/formats.R")
checks <- lapply(c("chd4_dnase_regions.tsv","chd4_dnase_effects.tsv"), verify_architecture)
peaks <- fread(file.path(tables36, "chd4_dnase_peaks.tsv.gz"))
old <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", c("chrom","start","clean")))
ref <- fread(file.path(original36,"reference.tsv.gz"), select = c("chrom","center","idx","valid"))
source <- fread("/data2/codex/work/retained/architecture/GSE138822_chd4DhsDiffBindDeSeq2ReportAll.txt.gz")
source[, mid := (end - 1L + start) %/% 2L]
source[, `:=`(chrom = seqnames, bin = mid - mid %% 25000L, center = (mid + 500000L) %/% 1000000L * 1000000L)]
expected <- old[source, on = .(chrom, start = bin), clean]
within <- ref[source, on = .(chrom, center), valid]
checks$peaks <- check_columns(peaks, data.table(mid = source$mid, delta = -source$Fold,
                   selected = expected %in% TRUE & within %in% TRUE), "peak coordinates and direction")
write_comparisons(checks, "36k4.tsv")
