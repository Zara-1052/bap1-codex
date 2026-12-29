# 34_regional/section_34r1_rna_design.R
# Which RNA measurements could account for the adult PC1 association?
# Unit  one 25 kb bin, identified by chromosome and both boundaries
# Inputs  34f regional measurements, 34p1 masked DNA and 34q2 RNA
# Outputs  34_regional/tables/rna_adjust_{variables.tsv,design.rds,cohorts.tsv},
#          rna_prefix_error.tsv
# Working directory  research/R. Rscript 34_regional/section_34r1_rna_design.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
rna <- readRDS(file.path(out,"rna25.rds"))

# 34r1.1  Keep DNA endpoints out of the predictor list -------------------
# A trial used a broad 'near_' prefix. It picked up DNA measurements
# near active intervals, including bins with undefined fractions. Keep
# a record of those entries, then select only the two RNA neighborhoods.
local <- setdiff(grep("^cov_",names(d),value = TRUE),"cov_count")
initial <- grep("^(te_|wb_|near_|p12_|dev_)",names(d),value = TRUE)
other <- grep("^(te_|wb_|near_100_|near_500_|p12_|dev_)",names(d),value = TRUE)
incorrect <- setdiff(initial,other)
leak <- data.table(field = incorrect, missing = vapply(incorrect,function(k) sum(is.na(d[[k]])),0))
print(leak)
fwrite(leak,file.path(out,"rna_prefix_error.tsv"),sep = "\t")
combined <- c(local,other)
stopifnot(all(other %in% names(rna)), !any(grepl("_(fraction|mc|hmc|total)$",combined)),
          !anyDuplicated(combined), all(is.finite(as.matrix(d[, ..combined]))))
cat(length(local),"local terms and",length(other),"other RNA terms\n")

# 34r1.2  Add PC1 before RNA, then reverse the order ----------------------
# 'base' includes H2AK119ub and H3K36me2 change. 'history' adds early
# DNA, early PC1 and three early mark changes. Compare their predictions
# with and without adult PC1 and, separately, H2AK119ub.
models <- list(RNA_local = local, RNA_all = combined, RNA_P = c(combined,pc_change),
    PC1 = pc_change, base = structural, base_P = c(structural,pc_change),
    base_RNA = c(structural,combined), base_RNA_P = c(structural,combined,pc_change),
    base_RNA_P_noU = c(setdiff(structural,ub_change),combined,pc_change),
    history_RNA = c(history_fields,combined), history_RNA_P = c(history_fields,combined,pc_change),
    history_RNA_P_noU = c(setdiff(history_fields,ub_change),combined,pc_change))
tests <- model_pairs(
    c("RNA_all","PC1","base","base","base_P","base_RNA","base_RNA_P_noU","history_RNA","history_RNA_P_noU"),
    c("RNA_P","RNA_P","base_P","base_RNA","base_RNA_P","base_RNA_P","base_RNA_P","history_RNA_P","history_RNA_P"))
fields <- rbindlist(lapply(names(models),function(name) data.table(model = name,feature = models[[name]])))
fwrite(fields,file.path(out,"rna_adjust_variables.tsv"),sep = "\t")

# 34r1.3  Distinguish absence of counts, absence of genes and off-peak DNA
# Each eligibility flag has a separate column. Keep observations outside
# the selected subset so the alternatives can be inspected side by side.
populations <- rna_populations(d)
cohorts <- data.table(cohort = names(populations), n = vapply(populations,sum,0))
cohorts[, excluded := nrow(d) - n]
cohorts[, masked_DNA := startsWith(cohort,"no_ATAC")]
cohorts[, masked_ub := cohort == "no_ATAC_remeasure_U"]
print(cohorts)
eligible <- cbind(d[, ..bed_keys],as.data.table(populations))
fwrite(cohorts,file.path(out,"rna_adjust_cohorts.tsv"),sep = "\t")
saveRDS(list(models = models, tests = tests, eligible = eligible),
        file.path(out,"rna_adjust_design.rds"))
cat("Saved RNA predictors, nested comparisons and eligibility in",out,"\n")
