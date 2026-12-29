# 56_pilot/section_56pi06_coverage_controls.R
# Can coverage and changing DNA levels explain a change in strand preference?
# Unit: one common CpG under a specified pair, age screen and coverage rule.
# Inputs: 56pi05 common sides and transferred masks, 56h measured and +21 scores.
# Outputs: 56_pilot/tables/pilot_shared_{support.tsv,effects.tsv.gz}, shared_models.rds.
# Working directory: research/R
# Rscript 56_pilot/section_56pi06_coverage_controls.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/pair_estimates.R")
panel <- paired_panel()
minimum_sites <- 100L
pairs <- lapply(1:2,function(b) readRDS(file.path(pilot_folder,paste0("shared_pair",b,".rds"))))
design <- pilot_design(panel$code,panel$shift)
colnames(design) <- shared_features
conditions <- c("pilot","common")

# 1. Inspect a genotype effect on shared strands. The fourth term
# below measures coverage imbalance, forward minus reverse presence.
batch1 <- pairs[[1]]$observed
rows <- which(panel_mask(panel,"gain","12")[batch1$site])
use <- batch1$site[rows]
base <- c("pilot","naive","level_removed","coverage")
outcomes <- batch1$response[rows,base]
first <- fit_paired_sites(design[use,],outcomes,panel$chrom[use])
print(first[,,"full"])
cat(length(use),"shared CpGs for batch 1, gain, screen 12\n")

# 2. Refit the same seven predictors for each eligibility rule. The
# common set requires He mapping, both strands in all four WGBS
# samples and the nanopore support mask. Every omission must have
# at least 100 observations. Save the indices even for a skipped fit.
selections <- rows_used <- models <- list()
for (b in 1:2) {
  pair <- pairs[[b]]
  for (mode in c(shared_modes,names(pair$transfer))) {
    shared <- mode %in% shared_modes
    measurement <- if (shared) pair$observed else pair$transfer[[mode]]
    mask <- if (shared) measurement$eligible[[mode]] else rep(TRUE,length(measurement$site))
    for (coverage in conditions) {
      eligible <- if (coverage=="common") mask & measurement$common else mask
      fields <- if (coverage=="common") shared_outcomes else base
      for (screen in pair_screens(b)) for (group in shared_cases) {
        proposed <- panel_mask(panel,group,screen)
        rows <- which(eligible & proposed[measurement$site])
        i <- measurement$site[rows]
        n <- length(i)
        minimum_chrom <- n-max(tabulate(panel$chrom[i],19L))
        fail <- minimum_chrom<minimum_sites
        skip <- if (fail) sprintf("fewer than %d shared sites after omission",minimum_sites) else ""
        id <- length(selections)+1L
        selections[[id]] <- data.frame(pair=b,screen,group,mode,coverage,n,minimum_chrom,skip)
        rows_used[[id]] <- i
        if (fail) next
        fit <- fit_paired_sites(design[i,],measurement$response[rows,fields],panel$chrom[i])
        models[[paste(mode,group,coverage)]][[screen]] <- fit
      }
    }
  }
  cat("Measured batch",b,"with",length(selections),"cumulative selections\n")
}
support <- bind_rows(selections)
write_precise(support,file.path(pilot_folder,"pilot_shared_support.tsv"))
print(table(support$mode,support$skip!=""))

# 3. Applying different pilot masks to the same age tests whether
# a coverage difference by itself can generate an apparent effect.
for (age in c("age7","age79")) for (group in shared_cases) for (coverage in conditions) {
  key <- function(suffix) paste(paste("transfer",age,suffix,sep="_"),group,coverage)
  ctrl <- models[[key("ctrl")]]
  mut <- models[[key("mut")]]
  for (screen in intersect(names(ctrl),names(mut))) {
    models[[key("difference")]][[screen]] <- mut[[screen]]-ctrl[[screen]]
  }
}
saveRDS(list(support=support,site=rows_used,estimates=models),file.path(pilot_folder,"shared_models.rds"))

# 4. Average only complete sets of screens. These are paired
# differences within each batch, including the coverage controls.
report <- bind_rows(lapply(names(models),function(name) {
  fits <- models[[name]]
  if (length(fits)<4L) return(NULL)
  key <- strsplit(name," ",fixed=TRUE)[[1]]
  data.frame(mode=key[1],group=key[2],coverage=key[3],paired_intervals(fits))
}))
print(report %>% filter(group=="gain",feature=="A",response %in% c("pilot","naive","fixed_odds","fixed_odds_nano"),
                        mode %in% c("same_observed","transfer_age7_difference","transfer_age79_difference")) %>%
              select(mode,coverage,response,value,lo,hi,pair1,pair2))
write_precise(report,file.path(pilot_folder,"pilot_shared_effects.tsv.gz"))
cat("Saved",nrow(report),"estimates and",sum(support$skip!=""),"exclusions in",pilot_folder,"\n")
