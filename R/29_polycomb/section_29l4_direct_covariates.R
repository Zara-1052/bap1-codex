# 29_polycomb/section_29l4_direct_covariates.R
# Would matching each H3K27ac and H2AK119ub fragment profile leave common support across the four groups?
# Unit    a site with 22 additional within-library CPM measurements and their log values
# Inputs  29l1 connected panel, 29l0 H3K27ac CPM and 29c11 optional adult H2AK119ub fragment counts
# Outputs 29_polycomb/tables/four_groups/connected/direct.rds and observed direct comparison features
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29l4_direct_covariates.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- "29_polycomb/tables/four_groups/connected"
panel <- readRDS(file.path(out,"main.rds"))
input <- readRDS("29_polycomb/tables/connected/four_input.rds")
site_table <- fread("29_coding/tables/count_sites.tsv.gz")
depth <- fread("29_coding/tables/extension/fragment_depth_ub.tsv")
members <- match(panel$d$landmark,site_table$landmark)
stopifnot(!anyNA(members),all(panel$d$center==site_table$center[members]),
          identical(input$sites$landmark,panel$d$landmark),nrow(depth)==12L,
          all(depth$condition==rep(c("ctrl","mut"),each=6L)),all(depth$rep==rep(1:6,2L)))

# 29l4.1  Use individual H2AK119ub counts at the shared sites ----
# Keep the historical 4,001 bp and MAPQ 30 rule. Counts are scaled
# by the number of proper pairs passing that threshold on autosomes.
ub <- vapply(depth$key,function(id) {
  path <- file.path("29_coding/tables/counts",paste0(id,".rds"))
  record <- readRDS(path)
  stopifnot(record$sample$key==id)
  record$values$sites[members,"map30_local"]
},integer(nrow(panel$d)))
ub_cpm <- sweep(ub*1e6,2L,depth$map30,"/")
ac_cpm <- cbind(input$signals$ac_cpm[,1L,],input$signals$ac_cpm[,2L,])
stopifnot(ncol(ac_cpm)==10L,all(is.finite(ub_cpm)),all(ub_cpm>=0))
profiles <- list(ac=ac_cpm,ub=ub_cpm)

# 29l4.2  Add raw CPM and log2(CPM + 0.25) as separate constraints ----
# The ub program was available in the historical code but is outside
# its recorded rebuild sequence. This is an additional execution.
extra <- character()
for (mark in names(profiles)) {
  x <- profiles[[mark]]
  n <- ncol(x)%/%2L
  for (j in seq_len(ncol(x))) {
    labels <- paste0(c("cpm_","log_"),mark,j-1L)
    panel$d[,(labels):=list(x[,j],historical_log(x[,j]+.25))]
    extra <- c(extra,labels)
  }
  panel$follow[,(paste0(mark,c("_control_counts","_mutant_counts"))):=
                  list(rowMeans(x[,seq_len(n)]),rowMeans(x[,n+seq_len(n)]))]
}
panel$common <- c(panel$common,extra)
stopifnot(length(extra)==44L,!anyDuplicated(panel$common))
print(head(panel$d[,c("landmark","cpm_ac0","log_ac0","cpm_ub0","log_ub0"),with=FALSE]))
write_precise(panel$d[,c("landmark",extra),with=FALSE],file.path(out,"direct_covariates.tsv.gz"))
saveRDS(panel,file.path(out,"direct.rds"))
cat("Saved",length(extra),"additional measurements per site in",out,"\n")
cat("For this extra fit run 29l2 with BAP1_POLYCOMB_PANEL=29_polycomb/tables/connected and BAP1_POLYCOMB_GROUPS=direct\n")
