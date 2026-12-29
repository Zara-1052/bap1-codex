# 35_partners/section_35e2_adjust_partner_effects.R
# Can measured RNA and chromatin account for agreement between contact partners?
# Unit  one 25 kb genomic position measured in two DNA batches or RNA subsets
# Inputs  34r1 and 34r4 model terms, 34b library log CPM, 35d1 DNA measurements
# Outputs  35_partners/tables/residuals.rds and split_rna.tsv
# Working directory  research/R. Rscript 35_partners/section_35e2_adjust_partner_effects.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/regions.R")
source("34_regional/rna_inputs.R")
source("shared/decimal_input.R")
out <- "35_partners/tables"
regional <- "34_regional/tables"
d <- rna_inputs(regional)
values <- readRDS(file.path(out,"responses.rds"))
models <- readRDS(file.path(regional,"rna_adjust_design.rds"))$models
components <- readRDS(file.path(regional,"rna_ablation_design.rds"))$terms
rna <- as.data.table(tsv_decimal(file.path(regional,"rna_bin_logcpm.tsv.gz")))
libraries <- fread(file.path(regional,"rna_bin_libraries.tsv"))
for (field in position_fields) {
    stopifnot(all(d[[field]] == values[[field]]),all(d[[field]] == rna[[field]]))
}

# 35e2.1  Predict each signal using other chromosomes only ----------------
# Estimate DNA terms in batches separately. Both the anchor and each
# flank lie on the same test chromosome. The residual comparison can
# remove effects shared with the local marks but cannot identify causes.
terms <- list(early_state = early_state,early = c(early_state,early_marks,early_pc),
       RNA = models$RNA_all, chromatin = models$base_P, chromatin_RNA_levels = components$base_level_PC,
       chromatin_RNA = models$base_RNA_P, all = models$history_RNA_P)
targets <- c("fraction_b1","fraction_b2","total_b1","total_b2")
y <- as.matrix(values[, ..targets])
predicted <- chromosome_predictions(d,terms,y,numerical_order = "release")
residual <- list(unadjusted = y,sex_interaction = as.matrix(values[,paste0("null",targets),with = FALSE]))
for (name in names(terms)) residual[[name]] <- y - predicted[[name]]
print(residual$all[1:3, ])
measurements <- list()
for (name in names(residual)) {
    measurements[[name]] <- list(fraction = residual[[name]][,1:2],total = residual[[name]][,3:4])
}

# 35e2.2  Split the local nuclear RNA data between disjoint animals -------
# The RNA here measures assigned fragments over the entire bin. The
# earlier 35d1 sensitivity used gene-start workbook expression instead.
groups <- list(first = c(1L,3L,5L), second = c(2L,4L,6L,7L))
contrasts <- matrix(NA_real_,nrow(d),2L)
identity <- list()
for (j in 1:2) {
    ctrl <- paste0("RNAseqLateCtrl",groups[[j]])
    mut <- paste0("RNAseqLateMut",groups[[j]])
    identity[[j]] <- cbind(subset = j,libraries[sample %in% c(ctrl,mut), .(sample,age_days,sex)])
    contrasts[,j] <- replicate_means(as.matrix(rna[, ..mut])) - replicate_means(as.matrix(rna[, ..ctrl]))
}
table <- rbindlist(identity)
stopifnot(!anyDuplicated(table$sample),setequal(table$sample,libraries$sample),
          max(abs((3*contrasts[,1] + 4*contrasts[,2])/7 - d$cov_change)) < 1e-8)
print(table)
measurements$unadjusted$RNA <- contrasts
saveRDS(list(keys = d[, ..position_fields],measurements = measurements,models = terms),
        file.path(out,"residuals.rds"))
fwrite(table,file.path(out,"split_rna.tsv"),sep = "\t")
cat("Saved regional cross-batch measurements and seven sets of covariates in",out,"\n")
