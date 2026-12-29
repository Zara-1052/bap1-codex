# 29_marker_signals/section_29ms05_summit_measurements.R
# Which chromatin libraries and RNA measurements can be compared at the 4,752 prespecified active gains?
# Unit    one summit, measured library and paired-fragment policy
# Inputs  29j01 active site definitions, 29l0 K36 and RNA panels, 29c11–12 counts and 29r12 P12 matrix
# Outputs 29_marker_signals/tables/ summit_profiles.rds and six assay count panels with totals and CPM
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms05_summit_measurements.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/marker_measurements.R")
out <- marker_root
dir.create(file.path(out,"extension"),showWarnings=FALSE,recursive=TRUE)
d <- joint_sites()
assays <- k36_panels(d,six=TRUE)
markers <- c("early","adult",marker_cases)

# 29ms05.1  Retain complete K36 control levels and held RNA pairs ----
# Reserve RNA pairs 3, 5, 6 and 7 for the RNA outcome. The first
# RNA covariate is the mean in the three other controls.
for (mark in k36_marks) {
  signal <- assays[[mark]]
  d[,(paste0(mark,"_ctrl")):=ordered_mean(signal[,1L,])]
  d[,(paste0(mark,"_change")):=ordered_mean(signal[,2L,]-signal[,1L,])]
}
d[,initial_rna:=ordered_mean(assays$rna[,rna_fit])]
d[,held_rna:=ordered_mean(assays$rna[,7L+rna_held]-assays$rna[,rna_held])]
stopifnot(!anyDuplicated(d$landmark),all(is.finite(d$held_rna+d$initial_rna)))
print(d[1:3,.(landmark,k36me2_ctrl,k36me2_change,initial_rna,held_rna)])
saveRDS(d,file.path(out,"summit_profiles.rds"))

# 29ms05.2  Normalize all counts against the corresponding template depth ----
# Keep P12 before P94 for the normal comparison. Every Bap1
# comparison is control followed by mutant. A change in fragment
# selection changes both the count and the library denominator.
for (mark in markers) {
  panel <- fragment_panel(mark,d,paired=mark!="normal")
  meta <- panel$key
  groups <- if (mark=="normal") c("P12","P94") else c("ctrl","mut")
  n <- nrow(meta)%/%2L
  stopifnot(identical(meta$condition,rep(groups,each=n)),all(meta$rep==rep(seq_len(n),2L)))
  measurements <- list()
  for (mode in marker_modes) {
    counts <- panel$counts[[paste0(mode,"_local")]]
    total <- panel$depth[[mode]]
    stopifnot(identical(rownames(counts),d$landmark),min(counts)>=0,min(total)>0)
    rate <- sweep(counts*1e6,2L,total,"/")
    measurements[[mode]] <- list(n=counts,rate=rate,total=total)
  }
  if (mark=="early") {
    # This larger matrix was prepared separately for site-level tests.
    large <- fread("29_raw/tables/precision/raw_early_active_map30.tsv.gz")
    i <- match(d$landmark,large$landmark)
    stopifnot(!anyNA(i),all(measurements$map30$n==as.matrix(large[i,meta$key,with=FALSE])))
  }
  print(meta[,.(assay,key,condition,rep,age,collection)])
  saveRDS(list(meta=meta,measurements=measurements),file.path(out,paste0("counts_",mark,".rds")))
}
cat("Saved",nrow(d),"summits and",length(markers),"raw assay panels in",out,"\n")
