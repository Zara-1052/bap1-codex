# 26_igg/section_26ab_spatial_profiles.R
# Does the similarity to the IgG profile depend on regional scale?
# Unit: one 10 kb or 1 Mb window with adequate readable territory.
# Inputs: 26y H2AK119ub and IgG track summaries.
# Outputs: tables/spatial/ window matrices, density cutoffs and
# correlations after separate per-track capping.
# Working directory: research/R
# Rscript 26_igg/section_26ab_spatial_profiles.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "26_igg/tables"
out <- file.path(root,"spatial")
dir.create(out,showWarnings=FALSE)
igg <- paste0("IgGnegCtrl",1:2)
ub <- paste0("H2AK119ub",rep(c("Ctrl","Mut"),each=6L),1:6)
tracks <- c(igg,ub)
depths <- c("10kb"=5000L,"1Mb"=300000L)

# 26ab.1  Match every chromosome and window before binding the tracks ----
# The all-readable 1 Mb and 10 kb denominators are the same territory
# at different scales. Only the larger table has separate quiet counts.
for (i in seq_along(tracks)) {
  name <- tracks[i]
  d <- readRDS(file.path(root,"coverage",paste0(name,".rds")))
  if(i==1L) {
    k <- d$kb[,.(chrom,kb10,readable_bp)]
    m <- d$mb[,.(chrom,mb,quiet_bp,readable_bp,mean_rf)]
    stopifnot(!anyDuplicated(k,by=c("chrom","kb10")),!anyDuplicated(m,by=c("chrom","mb")))
  }
  stopifnot(identical(d$kb$chrom,k$chrom),identical(d$kb$kb10,k$kb10),
      identical(d$kb$readable_bp,k$readable_bp),identical(d$mb$chrom,m$chrom),
      identical(d$mb$mb,m$mb),identical(d$mb$quiet_bp,m$quiet_bp),identical(d$mb$readable_bp,m$readable_bp))
  k[,(name):=d$kb$signal]
  m[,(paste0(c("q_","r_"),name)):=list(d$mb$quiet,d$mb$readable)]
}
write_precise(m,file.path(out,"mb_table.tsv.gz"))
saveRDS(k,file.path(out,"bins10kb.rds"))
print(m[quiet_bp>=200000L][1:3,1:7])

# 26ab.2  Compare tracks over the same eligible windows ----
# Spearman uses the uncapped density. Pearson uses log(1+density)
# after clipping each track at its own 99.9th percentile.
pairs <- rbind(data.table(a=igg[1L],b=tracks[-1L]),
               data.table(a=igg[2L],b=ub),
               data.table(a=ub[1L],b=ub[c(2L,7L)]))
comparisons <- limits <- eligibility <- list()
for (scale_id in names(depths)) {
  data <- if (scale_id=="10kb") k else m
  fields <- if (scale_id=="10kb") tracks else paste0("r_",tracks)
  include <- data$readable_bp>=depths[scale_id]
  eligibility[[scale_id]] <- data.table(scale=scale_id,n=nrow(data),kept=sum(include),cutoff=depths[scale_id])
  density <- as.matrix(data[include,..fields])/data$readable_bp[include]
  colnames(density) <- tracks
  cut <- apply(density,2L,quantile,probs=.999,type=7L,names=FALSE)
  clipped <- density
  for (track in tracks) clipped[,track] <- pmin(density[,track],cut[track])
  limits[[scale_id]] <- data.table(scale=scale_id,track=tracks,cut,
          changed=colSums(density!=clipped),ties=colSums(sweep(density,2L,cut,"==")))
  ranks <- cor(density,method="spearman")
  pearson <- cor(log1p(clipped))
  positions <- cbind(match(pairs$a,tracks),match(pairs$b,tracks))
  comparisons[[scale_id]] <- data.table(scale=scale_id,a=pairs$a,b=pairs$b,n=nrow(density),
           spearman=ranks[positions],pearson_log1p_capped=pearson[positions])
}
result <- rbindlist(comparisons)
print(result[a=="IgGnegCtrl1" & b %in% c("IgGnegCtrl2","H2AK119ubCtrl1")])
write_precise(result,file.path(out,"correlations_10kb_1mb.tsv"))
write_precise(rbindlist(limits),file.path(out,"spatial_caps.tsv"))
write_precise(rbindlist(eligibility),file.path(out,"spatial_eligibility.tsv"))
cat("Saved regional profiles in",out,"\n")
