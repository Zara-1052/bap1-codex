# 29_sides/section_29s04_repeat_with_controls.R
# Could nearby events, gene orientation or baseline H3K27me3 explain the side selection?
# Unit    one distance-specific roster and split of the six H3K36me2 pairs
# Inputs  29s01 complete summit set, 29s02 splits, 03a GENCODE vM25 genes
# Outputs 29_sides/tables/ side_refit memberships, fit details, gene orientation and weights
# From research/R in mariner_env run
# Rscript 29_sides/section_29s04_repeat_with_controls.R

library(data.table)
setDTthreads(1L)
source("29_sides/side_selection.R")
out <- side_root
d <- side_sites()
k36 <- side_k36()
genes <- m25()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s04.1  Define independent neighborhoods in decreasing control H3K27ac ----
# A complete span contains the summit tile plus 50 tiles on each
# side. Suppress any later center within 100 tile steps of a chosen
# one, breaking control ties toward the lower genomic coordinate.
disjoint <- rep(FALSE,nrow(d))
for (chr in autos) {
  i <- which(d$chrom==chr)
  i <- i[order(-d$ac_c[i],d$center[i])]
  blocked <- rep(FALSE,ceiling(bp[[chr]]/1000))
  for (j in i) {
    m <- d$tile[j]+1L
    if (blocked[m]) next
    disjoint[j] <- TRUE
    blocked[max(1L,m-100L):min(length(blocked),m+100L)] <- TRUE
  }
  stopifnot(all(diff(sort(d$tile[i[disjoint[i]]]))>=101L))
}
# A newly acquired peak lacks a control peak and gains one in the
# mutant. Separately trim the largest 5% of central me3 responses.
all_sites <- rep(TRUE,nrow(d))
limit <- as.numeric(quantile(d$me3_d,.95,type=7))
eligible <- list(complete=all_sites,nonoverlap=disjoint,no_new=!d$relative_new,
   drop_top=d$me3_d<limit,held=d$held,baseline_A=all_sites,baseline_B=all_sites,normal=all_sites)
adjust <- list(baseline_A="me3_c_A",baseline_B="me3_c_B",
               normal=c("P7","P21","P7_ac","P21_ac","P21_k36"),within_gene="gene_dir")
print(vapply(eligible,sum,0))

# 29s04.2  Require a single gene containing the entire paired region ----
# Use the bounding interval, including the gap and summit. Even
# a partial overlap with a second coding gene makes direction
# ambiguous. Keep all hits to expose those exclusions.
overlaps <- plans <- list()
position <- d[,.(landmark,chrom,center,held)]
for (band in bands) {
  edge <- ranges[region==band,high]
  span <- d[,.(landmark,chrom,start=(tile-edge)*1000L,end=(tile+edge+1L)*1000L)]
  hits <- matches(span,genes)
  i <- hits$i
  j <- hits$j
  inside <- span$start[i]>=genes$start[j] & span$end[i]<=genes$end[j]
  unique_gene <- tabulate(i,nbins=nrow(d))[i]==1L
  keep <- unique_gene & inside
  orientation <- integer(nrow(d))
  orientation[i[keep]] <- ifelse(genes$strand[j[keep]]=="+",1L,-1L)
  d[,(side_field(band,"gene_dir")):=orientation]
  position[,(side_field(band,"gene_dir")):=orientation]
  overlaps[[band]] <- cbind(span[i],data.table(ensembl=genes$ensembl[j],symbol=genes$name[j],
       strand=genes$strand[j],inside=inside,sole=unique_gene,retained=keep))
  eligible$within_gene <- orientation!=0L
  for (scope in names(eligible)) plans[[length(plans)+1L]] <-
    list(band=band,scope=scope,mask=eligible[[scope]],extra=adjust[[scope]])
}
print(overlaps$outer[, .N,by=.(inside,sole,retained)])
write_precise(rbindlist(overlaps,idcol="region"),file.path(out,"gene_overlaps.tsv.gz"))
write_precise(position,file.path(out,"side_refit_positions.tsv.gz"))

# 29s04.3  Recompute the upper quartile within each roster ----
# All fits keep the original local adjustment and independent K36
# control. For baseline A or B add the corresponding half of control
# H3K27me3. The opposite half supplies the eventual adult readout.
refit_sides <- function(plan) {
  x <- d[plan$mask]
  panel <- k36[[plan$band]][plan$mask,,,drop=FALSE]
  fit <- side_comparison(x,"k36me2",plan$band,"local",.25,k36_splits(panel),extra=plan$extra)
  fit$audit[,scope:=plan$scope]
  if (!is.null(fit$weights)) fit$weights[,scope:=plan$scope]
  fit
}
fits <- parallel::mclapply(plans,refit_sides,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("Plan ",bad[1L]," ",fits[[bad[1L]]])
combined <- save_orientations(fits,"side_refit")
support <- combined$support
groups <- support[,.(n=first(n_sites),n_eligible=first(used),fits=sum(supported),
              mean_chosen=mean(score,na.rm=TRUE),held_contrast=mean(holdout,na.rm=TRUE),
              max_smd=max(max_abs_smd,na.rm=TRUE),ess_right=mean(ess_right,na.rm=TRUE),
              ess_left=mean(ess_left,na.rm=TRUE)),by=.(scope,region)]
print(groups[region=="outer"])
write_precise(groups,file.path(out,"side_refit_groups.tsv"))
cat("Saved",nrow(groups),"rosters in",out,"\n")
