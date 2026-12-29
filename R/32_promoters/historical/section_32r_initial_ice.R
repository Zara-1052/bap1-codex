# 32_promoters/historical/section_32r_initial_ice.R
# Could the native ICE vector have been used as a multiplicative correction?
# Unit  one 5 kb Cooler library and its region-level depth profile
# Inputs  32a–b factors and counts, 32d per-chromosome marginal comparisons
# Outputs  32_promoters/historical/ice_convention.tsv
# Working directory  research/R. Rscript 32_promoters/historical/section_32r_initial_ice.R
#
# Archived alternative only. The early script required a strong negative
# association before it could multiply by a native factor. This test
# asks whether any of the twelve maps could satisfy that requirement.

suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "32_promoters/tables"
sources <- fread(file.path(out,"cooler_sources.tsv"))
marginals <- fread(file.path(out,"ice_marginals.tsv"))
autosomes <- paste0("chr",1:19)

# 32r.1  Compare depth and the native factor without first inverting it --
test_convention <- function(stage,id,path) {
    prefix <- paste(stage,id,sep = "_")
    counts <- as.data.table(readRDS(file.path(out,"maps",paste0(prefix,"_coverage.rds"))))
    map <- open_cooler(path)
    on.exit(map$close())
    index <- cooler_index(map,5000L)
    ch <- rep(index$chromosomes,diff(index$offsets))
    use <- ch %in% autosomes
    stopifnot(all(counts$chrom == ch[use]),all(counts$start == cooler_values(map[["bins/start"]])[use]))
    native <- readRDS(file.path(out,"ice",paste0(prefix,"_ice.rds")))[use]
    counts[, depth := mid + far]
    counts[, scaled := depth/median(depth),by = chrom]
    keep <- counts$scaled >= .2 & counts$scaled <= 4 & is.finite(native) & native > 0
    rho <- cor(native[keep],counts$scaled[keep],method = "spearman")
    comparison <- marginals[age == stage & sample == id]
    data.table(age = stage,sample = id,n = sum(keep),rho,
        old_gate = rho < -.8, current_gate = rho > .8, raw_cv = mean(comparison$raw_cv),
        multiply_cv = mean(comparison$multiplied_cv),divide_cv = mean(comparison$divided_cv))
}
results <- rbindlist(lapply(seq_len(nrow(sources)),function(i) {
    test_convention(sources$age[i],sources$sample[i],sources$path[i])
}))
print(results)
write_precise(results,"32_promoters/historical/ice_convention.tsv")
cat("Saved the two ICE sign tests and mean marginal variation across three chromosomes\n")
