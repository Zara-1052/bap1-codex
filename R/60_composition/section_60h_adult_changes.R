# 60_composition/section_60h_adult_changes.R
# How large are the adult differences that a composition model must explain?
# Unit    A mean percentage per laboratory DNA pool and genomic panel
# Inputs  60f chemistry, 60g locus weights, 34,40,41 independently derived effects
# Outputs 60_composition/tables/{lab_targets_sum,lab_targets_mod,lab_check,P12_target_profiles}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60h_adult_changes.R

suppressPackageStartupMessages({library(Matrix);library(dplyr)})
source("60_composition/panel_scores.R")
out <- "60_composition/tables"
samples <- read.delim(file.path(out,"lab_samples.tsv"))
summary <- list()

# 60h.1  Compare the four sex-by-batch pairs
# A locus has the same total weight in each pool. Multiplication by the
# sparse weight matrix first averages CpGs within loci, then loci within
# panels. A peak can therefore contribute with a single covered CpG.
for (kind in c("sum","mod")) {
  w <- readRDS(file.path(out,paste0("weights_",kind,".rds")))
  filename <- if (kind == "sum") "target_sets.tsv" else "target_sets_mod.tsv"
  info <- read.delim(file.path(out,filename))
  stopifnot(identical(colnames(w),info$panel))
  y <- lab_levels(w,kind)
  result <- genotype_summary(info,y)
  print(result[startsWith(result$panel,"atac_"),c("panel","n_loci","control","mutant","delta","lo","hi")])
  summary[[kind]] <- result
  readr::write_tsv(result,file.path(out,paste0("lab_targets_",kind,".tsv")),num_threads = 1)
  if (kind == "sum") {
    # Bulk P12 samples later provide extra sensitivity profiles, with no
    # assumption that they represent a purified immature granule state.
    early <- early_summary(info,w,samples)
    readr::write_tsv(early,file.path(out,"P12_target_profiles.tsv"),num_threads = 1)
  }
}

# 60h.2  Check the classified-sum route against three upstream estimates
# The earlier Frank and regional tables were imported at ten significant
# digits. Here keep those original displays alongside unrounded differences.
spatial <- read.delim("40_spatial/tables/paired_estimates.tsv") %>%
  filter(effect == "adult",subset == "primary",mark == "sum",region != "core_minus_flank",assay != "ring") %>%
  transmute(panel = paste(assay,group,region,sep = "_"),n,old_pp = delta)
frank <- read.delim("41_development/tables/frank_CG.tsv.gz") %>%
  filter(subset == "AC",stage == "adult",mark == "sum",class %in% c("early","late"),
         region %in% c("core_matched","flank_matched")) %>%
  transmute(panel = paste("frank",ifelse(class == "early","Early","Late"),sub("_matched","",region),sep = "_"),
            n,old_pp = as.numeric(sprintf("%.10g",delta)))
regional <- read.delim("34_regional/tables/axis25_grid.tsv") %>%
  transmute(panel = paste0("U",U_quintile,"_P",PC_quintile),n = bins,old_pp = as.numeric(sprintf("%.10g",total)))
comparison <- bind_rows(spatial,frank,regional) %>%
  left_join(select(summary$sum,panel,n_loci,independent_pp = delta),by = "panel",relationship = "one-to-one") %>%
  mutate(error = independent_pp-old_pp)
bad <- filter(comparison,is.na(n_loci) | n != n_loci | abs(error) >= 1e-5)
if (nrow(bad)) {print(bad[1, ]);stop("Check common site selection")}
print(head(arrange(comparison,desc(abs(error)))))
readr::write_tsv(select(comparison,-n_loci),file.path(out,"lab_check.tsv"),num_threads = 1)
cat("Saved",nrow(comparison),"cross-study comparisons and both sets of adult panel means to",out,"\n")
