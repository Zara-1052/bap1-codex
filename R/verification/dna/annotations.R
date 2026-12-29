# Rscript verification/dna/annotations.R
# Check the historical shared configurations using the two dated lab trees.
source("verification/core/compare.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
source_dir <- c(P12=file.path(repos,"early-modality"),adult=file.path(repos,"mariner_hi-c/biomodal/downstream"))
out <- "06_reported_regions/historical/annotations"
checks <- list()
# The two archived R scripts used write.table. Require 1e-12 relative
# on printed decimal fields and exact direction, class and membership.
for (age in names(source_dir)) {
  folder <- file.path(source_dir[age],"plots/visualizations/tables")
  joint <- read_tsv(file.path(out, paste0(age,"_coordinated.tsv")))
  reference <- read_tsv(file.path(folder,"coordinated_changes.tsv"))
  checks[[paste(age,"pairs")]] <- compare_tables(joint, reference, paste(age,"coord"), "gene",
       setdiff(names(joint),c("gene","coordinated_pattern")), 0, 1e-12)
  for (mark in if (age == "P12") c("mc","hmc") else "mc") {
    x <- as.data.frame(readRDS(file.path(out,paste0(age,"_",mark,"_original.rds"))))
    y <- read_tsv(file.path(folder,paste0("dmr_chromatin_state_annotation",
                                        if (mark == "hmc") "_hmc" else "", ".tsv")))
    continuous <- c("mean_coverage","mean_mod_group1","mean_mod_group2","mod_fold_change","mod_difference",
                    "test_statistic","dmr_pvalue","dmr_qvalue","neg_log10_q")
    checks[[paste(age,mark)]] <- compare_tables(x,y,paste(age,mark),"gene", continuous,0,1e-12)
  }
  classes <- read_tsv(file.path(out,paste0(age,"_mc_classes.tsv")))
  target <- read_tsv(file.path(folder,"chromatin_state_summary.tsv"))
  checks[[paste(age,"summary")]] <- compare_tables(classes,target,paste(age,"classes"),"chromatin_state",
              grep("^(mean|median)",names(target),value=TRUE),0,1e-12)
}
save_comparison(do.call(rbind,checks), "verification/dna/annotations.tsv")
