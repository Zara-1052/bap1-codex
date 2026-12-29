# 55_regulatory/section_55b_disjoint_groups.R
# Do H3K4me3 and RING1B gains mark less modified adult DNA than H3K27ac loss?
# Unit: 500 bp window in a particular pool split and chromatin comparison.
# Inputs: 55a predictions, 45ae histories and 01a pool order.
# Outputs: 55_regulatory/tables/gain_quadratic_{main,pairs,others}_{assignments,
# support,problems,omissions} and gain_quadratic_main_weights.rds.
# Working directory: research/R
# Rscript 55_regulatory/section_55b_disjoint_groups.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/chromatin_matches.R")
tables <- "55_regulatory/tables"
direction <- "gain"
method <- "quadratic"
assignments <- data.frame(sex_folds,direction)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
windows <- regulatory_grid()

# 1. Trace one selection from chromatin through the control-DNA match.
# A site with both nominations belongs to neither arm. The index group
# has increased H3K4me3 AND increased RING1B. Ac refers to lower H3K27ac.
first <- normal_panel(windows,assignments[1, ],pools,tables,method)
KR <- with(first,flag_k4 & flag_ring)
Ac <- first$flag_ac_loss
overlap <- first[KR & Ac,c("site","chrom","start","k4_d","ring_d","ac_d")]
candidates <- first[xor(KR,Ac), ]
case <- candidates$flag_both
cells <- profile_bins(candidates,"normal")
fit <- stratified_overlap(candidates[calibrated_terms],case,cells)
weights <- colSums(fit$weights)
audit <- data.frame(candidates[c("site","chrom","start",pred_levels,"total_adult")],
                    case,cells,starting_mass=fit$initial,weights)
print(head(overlap))
print(head(filter(audit,weights==0)))
print(filter(audit,cells==cells[which(weights>0)[1]]) %>% head())
print(fit$diagnostics)
effect <- fit$weights %*% as.matrix(candidates[c("total_P12_ctrl","total_adult_ctrl",
        "total_P12","total_adult","total_interaction","mc_adult","hmc_adult")])
rownames(effect) <- c("Ac","KR")
print(rbind(effect,KR_minus_Ac=effect["KR", ]-effect["Ac", ]))

# 2. Repeat without changing what counts as an age gain. External
# coverage can change the population. Show eligible and retained counts
# for each rule before interpreting adjustments for other responses.
sets <- list(main="KR_vs_Ac",pairs=partners,others=separate_marks)
compare_assignment <- function(i,analysis) {
  meta <- assignments[i, ]
  t <- normal_panel(windows,meta,pools,tables,method)
  populations <- if (analysis=="main") c("core","common","atlas","regional") else c("core","common")
  fits <- list()
  for (contrast in sets[[analysis]]) for (population in populations) {
    result <- match_population(t,meta,contrast,population)
    fits[[paste(contrast,population)]] <- result
    cat(analysis,i,contrast,population,nrow(result$support),"models\n")
  }
  fits
}
for (analysis in names(sets)) {
  parts <- parallel::mclapply(seq_len(nrow(assignments)),compare_assignment,analysis=analysis,
                              mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(parts,is.list,TRUE))
  if (length(bad)) stop(parts[[bad[1]]])
  fits <- unlist(parts,recursive=FALSE,use.names=FALSE)
  extract <- function(key) bind_rows(lapply(fits,"[[",key))
  diagnostics <- extract("support")
  effects <- extract("records")
  omitted <- unlist(lapply(fits,"[[","estimates"),recursive=FALSE,use.names=FALSE)
  problems <- extract("errors")
  if (!nrow(problems)) problems <- data.frame(assignments[0, ],mode=character(),contrast=character(),
                       model=character(),message=character(),n_case=integer(),n_other=integer())
  stopifnot(nrow(effects)==length(omitted))
  print(count(diagnostics,contrast,mode,status))
  prefix <- file.path(tables,paste(direction,method,analysis,sep="_"))
  write_precise(diagnostics,paste0(prefix,"_support.tsv.gz"))
  write_precise(effects,paste0(prefix,"_assignments.tsv.gz"))
  write_precise(problems,paste0(prefix,"_problems.tsv"))
  saveRDS(list(keys=effects[1:8],values=omitted),paste0(prefix,"_omissions.rds"))
  if (analysis=="main") saveRDS(extract("weights"),paste0(prefix,"_weights.rds"))
  cat(prefix,nrow(effects),"arm estimates and",nrow(problems),"unsupported comparisons\n")
}
