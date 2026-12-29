# 46_ring_dna/section_46o_interaction.R
# Does the active-minus-other DNA contrast change more at dual gains?
# Unit: a set of four disjoint summit groups in each biological pool.
# Inputs: 46h common CpG windows, 46k site properties and 01a pools.
# Outputs: 46_ring_dna/tables/group_{interaction,summits}.tsv.gz
# Working directory: research/R
# Rscript 46_ring_dna/section_46o_interaction.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
source("46_ring_dna/activity_groups.R")
source("46_ring_dna/quartet_contrasts.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
lab <- readRDS(file.path(tables,"joint.rds"))$lab
pools <- dna_pools()
data.table::setDTthreads(1L)
groups <- activity_quartets(sites)
metrics <- c("mean","q25","q50","q75","q90","above5","above15","above30","above50","AUC")

# 1. Compare active and other sites separately within writer gain and
# below-cutoff sets. The final comparison subtracts the latter gap.
primary <- groups[["ub main"]]$groups
print(lengths(primary))
print(quartet_matrix)
first <- lab[,"core",paste0(pools$sample_id[1],"_total")]
means <- vapply(primary,function(i) mean(first[i]),numeric(1))
print(quartet_matrix%*%means)

# 2. Keep each summit behind the primary mean. Compare quantiles and
# frequency above nominal cutoffs to test for leverage by extreme sites.
summaries <- observations <- list()
windows <- list(core=lab[,"core", ],near=lab[,"near", ],flank=lab[,"flank", ],
                spatial=lab[,"core", ]-lab[,"flank", ])
for (set in groups) {
  g <- set$groups
  sizes <- setNames(as.list(lengths(g)),paste0("n",1:4))
  header <- data.frame(panel=set$panel,spec=set$spec,sizes)
  if (set$spec=="main") for (k in 1:4) {
    i <- g[[k]]
    z <- sites[i,c("panel","row","chrom","center","ub_direction","ring_direction","ac_direction",
                   "ctrl_ac","ctrl_me3","young_ac","young_me3","nearest_name","N_core","N_flank")]
    z$group <- rownames(quartet_matrix)[k]
    for (mark in dna_marks) for (j in 1:4) {
      ids <- pools$sample_id[(j-1L)*4L+1:4]
      z[[paste(mark,dna_groups[j],sep="_")]] <- rowMeans(windows$core[i,paste0(ids,"_",mark)])
    }
    observations[[length(observations)+1L]] <- z
  }
  for (zone in names(windows)) {
    tasks <- if (set$spec!="main" || zone=="spatial") "mean" else if (zone=="core") metrics else c("mean","AUC")
    for (metric in tasks) {
      q <- quartet_effects(windows[[zone]],g,metric,sites$chrom,pools)
      q$header <- data.frame(header,metric,region=zone,q$header,row.names=NULL)
      summaries[[length(summaries)+1L]] <- q
    }
  }
  cat(set$panel,set$spec,"sizes",lengths(g),"\n")
}
# 3. The chromosome jackknife holds the assayed pools fixed. Each library
# still contributes one statistic to the biological model in both ages.
effects <- fit_quartets(summaries,pools)
print(filter(effects,panel=="ub",spec=="main",region=="core",group=="difference",mark=="total") %>%
        select(metric,P12,adult,adult_lo,adult_hi,adult_chr_lo,adult_chr_hi,age_interaction))
write_precise(effects,file.path(tables,"group_interaction.tsv.gz"))
write_precise(bind_rows(observations),file.path(tables,"group_summits.tsv.gz"))
cat("Summit identities and interactions saved in",tables,"\n")
