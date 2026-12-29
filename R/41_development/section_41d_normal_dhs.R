# 41_development/section_41d_normal_dhs.R
# Which positions are supported by normal cerebellar DNase peaks at either age?
# Unit: a compact cluster of mm9 summits, with replicate support per endpoint.
# Inputs: 41c public peaks, mm9 and mm10 chains.
# Outputs: 41_development/tables/dhs_clusters.rds, frank_mm9.rds, mm10_frank.rds.
# Working directory: research/R
# Rscript 41_development/section_41d_normal_dhs.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("41_development/peak_calls.R")
source("41_development/reciprocal.R")
tables <- "41_development/tables"
chains <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "reference_data")
auto <- paste0("chr", 1:19)
max_gap <- 200L
max_span <- 500L
min_libraries <- 2L
setDTthreads(2L)
peaks <- readRDS(file.path(tables, "public_peaks.rds"))
frank <- peaks[!startsWith(names(peaks), "me3_")]

# 1. Pool both ages symmetrically. Number clusters in genomic order with
# chromosome names sorted as text, matching the public reference table.
ends <- grep("^dhs_(P7|P60)_", names(frank), value = TRUE)
summits <- rbindlist(lapply(ends, function(lib) {
  p <- frank[[lib]]
  data.table(chrom = p$chrom, summit = p$summit, library = lib,
             stage = strsplit(lib, "_")[[1]][2])
}))[chrom %in% auto]
setorder(summits, chrom, summit)
summits[, cluster := cumsum(c(TRUE, chrom[-1] != chrom[-.N] | diff(summit) > max_gap))]
print(head(summits, 12))

# 2. Several summits from one replicate provide a single vote. A chain
# of short gaps can span a long region. Keep that exclusion visible.
support <- unique(summits[, .(cluster, stage, library)])[, .N, by = .(cluster, stage)]
clusters <- summits[, .(chrom = first(chrom), left = min(summit), right = max(summit),
                        center = floor(median(summit)), n = .N), by = cluster]
clusters[, c("P7_support", "P60_support") := 0L]
clusters[support[stage == "P7"], P7_support := i.N, on = "cluster"]
clusters[support[stage == "P60"], P60_support := i.N, on = "cluster"]
clusters[, consensus := pmax(P7_support, P60_support) >= min_libraries]
clusters[, compact := right - left <= max_span]
print(clusters[, .N, by = .(consensus, compact)])
saveRDS(clusters, file.path(tables, "dhs_clusters.rds"))
sites <- as.data.frame(clusters[consensus & compact,
                       .(chrom, left, right, center, n, P7_support, P60_support)])

# 3. Replicates can overlap the pooled center even if their summit lies
# outside the cluster. Score the center against every original peak file.
scores <- lapply(frank, function(p) peak_calls(sites, p)$center)
calls <- cbind(sites, as.data.frame(scores))
endpoint <- function(early, late) {
  dplyr::case_when(early >= 2 & late == 0 ~ "Early", early == 0 & late >= 2 ~ "Late",
                   early >= 2 & late >= 2 ~ "Both", early == 0 & late == 0 ~ "Neither",
                   TRUE ~ "Uncertain")
}
detections <- function(mark, stage) {
  fields <- grep(paste0("^",mark,"_",stage,"_r[1-3]$"), names(calls))
  stopifnot(length(fields) %in% c(2L, 3L))
  rowSums(calls[fields] > 0)
}
calls$dhs_class <- endpoint(detections("dhs","P7"), detections("dhs","P60"))
calls$ac_class <- endpoint(detections("ac","P7"), detections("ac","P60"))
calls$zic_class <- endpoint(detections("zic","P7"), detections("zic","P60"))
calls$culture_class <- endpoint(detections("dhs","div0"), detections("dhs","div7"))
calls$summit_class <- endpoint(calls$P7_support, calls$P60_support)
print(with(calls, table(summit_class, dhs_class)))
print(with(calls, table(ac_class, dhs_class)))
saveRDS(calls, file.path(tables, "frank_mm9.rds"))

# 4. Now take the external positions to mm10. This direction establishes
# the independent reference set. The lab-first route in 41b answers a
# different question even though both require a reciprocal one-base match.
mapped <- reciprocal_positions(calls,
  rtracklayer::import.chain(file.path(chains, "mm9ToMm10.over.chain")),
  rtracklayer::import.chain(file.path(chains, "mm10ToMm9.over.chain")))
names(mapped)[3] <- "orientation"
mapped <- data.frame(mm9_chrom = calls$chrom, mm9_center = calls$center, mapped)
print(with(mapped, c(total = nrow(mapped), reciprocal = sum(!is.na(center)),
                     short = sum(ok401, na.rm = TRUE), long = sum(ok2k, na.rm = TRUE))))
saveRDS(mapped, file.path(tables, "mm10_frank.rds"))
cat("All original clusters, labels and mm10 positions saved in", tables, "\n")
