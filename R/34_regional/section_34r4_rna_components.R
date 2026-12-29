# 34_regional/section_34r4_rna_components.R
# Does local abundance or the change in RNA explain more of the PC1 association?
# Unit  one eligible 25 kb bin at four depth ranges or in a regional subgroup
# Inputs  34r1 regional data and RNA terms
# Outputs  34_regional/tables/rna_ablation_{design.rds,models.tsv,gains.tsv,
#          errors.tsv} and rna_context_rank.tsv
# Working directory  research/R. Rscript 34_regional/section_34r4_rna_components.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_projection.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
rna <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$RNA_all
targets <- age_targets[c("fraction","total","hmc")]

# 34r4.1  Separate terms that do and do not use the direction of change --
# Abundance combines level, variation and detection. The second set adds
# signed effects, with interactions that allow a change to matter more
# in active regions. Use identical observations for each comparison.
local_level <- c("cov_mean","cov_var","cov_log","cov_nonzero","cov_mean_sq","cov_size","cov_log_sq","cov_detected")
local_change <- c("cov_change","cov_logfold","cov_delta_activity","cov_fold_activity")
near_level <- c("near_100_mean","near_500_mean")
near_change <- c("near_100_change","near_500_change","near_100_interaction","near_500_interaction")
gene_levels <- c("n","den","exp","distance","nearExp")
gene_changes <- c("delta","raw","mass","best","nearest","weighted")
gene_level <- c(paste0("wb_",gene_levels),paste0("te_",gene_levels))
gene_change <- c(paste0("wb_",gene_changes),paste0("te_",gene_changes))
levels <- c(local_level,near_level,gene_level)
changes <- c(local_change,near_change,gene_change)
earlier <- grep("^(p12_|dev_)",rna,value = TRUE)
stopifnot(setequal(c(levels,changes),setdiff(rna,earlier)), !length(intersect(levels,changes)))
terms <- list(local_level = local_level, local_change = local_change,
    local_both = c(local_level,local_change), adult_levels = levels, adult_full = c(levels,changes),
    base = structural, base_local_level = c(structural,local_level),
    base_local = c(structural,local_level,local_change), base_level = c(structural,levels),
    base_change = c(structural,changes), base_adult = c(structural,levels,changes),
    base_allRNA = c(structural,rna), base_gene = c(structural,gene_level,gene_change),
    base_near = c(structural,near_level,near_change), base_prior = c(structural,earlier))
baseline <- grep("^base",names(terms),value = TRUE)
for (name in baseline) terms[[paste0(name,"_PC")]] <- c(terms[[name]],pc_change)
tests <- model_pairs(
    c(baseline,"local_level","adult_levels","base","base_local_level","base","base_level","base","base_adult"),
    c(paste0(baseline,"_PC"),"local_both","adult_full","base_local_level","base_local","base_level","base_adult",
      "base_adult","base_allRNA"))

# 34r4.2  Estimate the contribution of PC1 after each adjustment ----------
# The four count categories partition the population. The last three
# contrasts are separate restrictions and can overlap one another.
n <- d$cov_count
populations <- list(all = rep(TRUE,nrow(d)), zero = n == 0L, sparse = n >= 1L & n <= 99L,
    moderate = n >= 100L & n <= 499L, active = n >= 500L, clean_gene = !is.na(d$single),
    remote = d$clear_all_100, marked_AB = d$both & d$flip)
stopifnot(all(Reduce("+",populations[2:5]) == 1L))
saveRDS(list(terms = terms,tests = tests,targets = targets,
             cohorts = cbind(d[, ..bed_keys],as.data.table(populations))),file.path(out,"rna_ablation_design.rds"))
scores <- gains <- errors <- ranks <- list()
for (cohort in names(populations)) {
    x <- d[populations[[cohort]]]
    cat(cohort,nrow(x),"bins\n")
    fit <- regional_accuracy(x,targets,terms,tests,numerical_order = "release")
    scores[[cohort]] <- fit$metrics
    gains[[cohort]] <- fit$changes
    errors[[cohort]] <- fit$errors
    ranks[[cohort]] <- rna_correlations(x)
}
improvement <- rbindlist(gains,idcol = "cohort")
print(improvement[cohort == "all" & outcome == "fraction", .(model1,model2,delta_q2,p025,p975)])
write_precise(rbindlist(scores,idcol = "cohort"),file.path(out,"rna_ablation_models.tsv"))
write_precise(improvement,file.path(out,"rna_ablation_gains.tsv"))
write_precise(rbindlist(errors,idcol = "cohort"),file.path(out,"rna_ablation_errors.tsv"))
write_precise(rbindlist(ranks,idcol = "cohort"),file.path(out,"rna_context_rank.tsv"))
cat("Saved model contributions and direct correlations in",out,"\n")
