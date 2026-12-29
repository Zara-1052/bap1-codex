# 29_dna_counts/section_29dn04_support.R
# Does changing CpG depth alter the population carrying the H3K36me2 comparison?
# Unit    one previous high/low or left/right weight at one adult summit
# Inputs  29dn03 counts, 29h02, 29j, 29k18 central weights, 29s02, 04 and 12 side assignments
# Outputs weight definitions and effective support for every counting policy
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn04_support.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_sides/dna_panels.R")
source("29_dna_counts/dyad_measurements.R")
windows <- fread(file.path(out,"windows.tsv.gz"))
counts <- fread(file.path(out,"regional_support.tsv.gz"))
timing <- fread("29_timing/tables/timing_weights.tsv.gz")[population=="primary" & rule=="base"]
joint <- fread("29_joint/tables/joint_weights_all.tsv.gz")[test=="combined" & mode=="loc"]
six <- fread("29_k36/tables/six/six_weights.tsv.gz")[scope=="all"]
sides <- fixed_sides(extra=TRUE)
side_groups <- c("complete","within_gene","nonoverlap","b1","b2","full","full_B2","no_pair1")
panel <- windows[region=="center"][match(timing$landmark,landmark)]
stopifnot(!anyNA(panel$index),!anyDuplicated(panel$landmark),nrow(panel)==nrow(timing))

# 29dn04.1  Keep four distinct ways of selecting central summits ----
# A zero weight is intentional for summits outside each comparison.
# Across multiple splits a summit can receive both high and low mass.
match_weights <- function(labels,d,columns) {
  stopifnot(!anyDuplicated(d$landmark),all(d$landmark %in% labels))
  y <- matrix(0,length(labels),2L,dimnames=list(labels,c("high","low")))
  y[match(d$landmark,labels),] <- as.matrix(d[,..columns])
  stopifnot(min(y)>=0,all(abs(colSums(y)-1)<1e-10))
  y
}
center <- list(timing=match_weights(panel$landmark,timing,c("upper","lower")),
               joint_five=match_weights(panel$landmark,joint,c("w_high","w_low")))
for (name in c("k36me2_balanced","joint_all6_reestimated"))
  center[[name]] <- match_weights(panel$landmark,six[contrast==name],c("high","low"))
print(head(center$timing))
print(head(center$joint_five))
saveRDS(center,file.path(out,"fixed_center_weights.rds"))

# 29dn04.2  For paired sides, recover the same ordering on both sides ----
# Here a row's mass is split between choosing left and choosing
# right as the high side. Renormalize the total mass across retained
# pairs. A loss on either side removes the entire pair.
flanks <- list()
for (band in bands) {
  left <- windows[region==band & side=="left"]
  right <- windows[region==band & side=="right"]
  stopifnot(identical(left$landmark,right$landmark),identical(left$chrom,right$chrom))
  flanks[[band]] <- data.table(landmark=left$landmark,chrom=left$chrom,left=left$index,right=right$index)
}
mass <- list()
for (band in bands) for (group in side_groups) {
  label <- paste(group,band,sep=".")
  mass[[label]] <- side_mass(sides[[label]],flanks[[band]])
}
saveRDS(list(rows=flanks,mass=mass),file.path(out,"fixed_side_weights.rds"))
print(head(mass$complete.outer))

# 29dn04.3  Apply each support rule and save lost summits ----
# A center needs one contributing CpG. Each flank normally needs
# ten. Recheck one and thirty for the main original and equal-dyad
# assignments only. No side assignments are refit at this step.
summaries <- accepted <- list()
for (policy in policies) {
  eligible <- counts[mode==policy]
  stopifnot(identical(eligible$index,windows$index))
  keep <- eligible$ncg[panel$index]>0
  for (group in names(center)) {
    w <- center[[group]]
    present <- rowSums(w)>0
    retained <- colSums(w*keep)
    stopifnot(all(retained>0))
    used <- sweep(w*keep,2L,retained,"/")
    support <- data.table(mode=policy,group=group,region="center",min_cg=1L,
       n0=sum(present),n=sum(present & keep),support=mean(retained),
       ess=1/sum(rowMeans(used)^2),upper_n=sum(used[,1]>0),lower_n=sum(used[,2]>0),
       high_fraction=retained[1L],low_fraction=retained[2L])
    label <- paste(policy,group,"center",1L,sep="/")
    summaries[[label]] <- support
    accepted[[label]] <- list(keep=keep,w=used)
  }
  for (band in bands) for (group in side_groups) {
    w <- mass[[paste(group,band,sep=".")]]
    rows <- flanks[[band]]
    minimum <- pmin(eligible$ncg[rows$left],eligible$ncg[rows$right])
    thresholds <- if (group=="complete" && policy %in% c("legacy","equal")) c(1L,10L,30L) else 10L
    for (cutoff in thresholds) {
      present <- rowSums(w)>0
      use <- present & minimum>=cutoff
      retained <- sum(w[use,])
      stopifnot(sum(use)>40L,retained>0)
      used <- w[use,,drop=FALSE]/retained
      label <- paste(policy,group,band,cutoff,sep="/")
      summaries[[label]] <- data.table(mode=policy,group=group,region=band,min_cg=cutoff,
          n0=sum(present),n=sum(use),support=retained,ess=1/sum(rowSums(used)^2))
      accepted[[label]] <- list(keep=use,w=used)
    }
  }
}
support <- rbindlist(summaries,idcol="label",fill=TRUE)
label <- "equal/complete/outer/10"
w <- mass$complete.outer
missing <- flanks$outer[rowSums(w)>0 & !accepted[[label]]$keep]
print(missing)
print(support[group=="complete" & region=="outer",.(mode,min_cg,n0,n,support,ess)])
saveRDS(accepted,file.path(out,"retained_weights.rds"))
write_precise(support,file.path(out,"support.tsv"))
write_precise(missing,file.path(out,"excluded_outer.tsv"))
cat("Saved",nrow(support),"sets of fixed and retained weights in",out,"\n")
