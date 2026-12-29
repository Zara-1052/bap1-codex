# 29_specificity/section_29sp16_normal_ranks.R
# Which normal rank differences are associated with adult chromatin responses?
# Unit    a percentile per active site in each P7 or P21 profile and a rank correlation within a chromosome panel
# Inputs  29sp04 clean grid, 29sp09 profile means and 29j01 measured adult effects
# Outputs 29_specificity/tables/ normal_ranks.tsv.gz, laas_correlations.tsv and omission correlations
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp16_normal_ranks.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
source("29_joint/relative_acquisition.R")
out <- specific_root
d <- joint_sites()
public <- readRDS(file.path(out,"public_windows.rds"))
assays <- c("H3K36me2","H3K36me3","H3K9me3","H3K27ac","H3K27me3")
adult_fields <- c("me3_d","me3_c","e_me3_d","k36me2_c","k36me2_d","k36me3_c","k36me3_d","ac_d","atac_d","ring_d")
fields <- unlist(lapply(assays,function(mark)paste(rep(c("P7","P21"),each=2L),mark,c("IP","adj"),sep="_")))
profile <- as.data.table(tsv_decimal(file.path(out,"laas_all_regions.tsv.gz"),
          columns=c("landmark","part","chrom","start",fields)))

# 29sp16.1  Verify the shift onto a common 4 kb grid ----
stopifnot(identical(public$landmark,profile$landmark),identical(public$part,profile$part))
profile[,eligible:=public$clean]
p <- profile[startsWith(landmark,"ub_")][match(d$landmark,landmark)]
stopifnot(identical(p$landmark,d$landmark),identical(p$chrom,d$chrom),max(abs(p$start+2000L-d$center))<=500L)
use <- which(p$eligible)
cat(length(use),"of",nrow(p),"rounded sites retained\n")

# 29sp16.2  Rank within each age on the same sites ----
# Ranks run from 1/n through 1. The age difference compares
# relative ordering. One public profile cannot resolve a
# quantitative developmental change in absolute abundance.
ranks <- list()
for (mark in assays) for (variant in c("IP","adj")) {
  label <- paste(mark,variant,sep="_")
  for (age in c("P7","P21")) {
    y <- p[[paste0(age,"_",label)]]
    stopifnot(all(is.finite(y)))
    ranks[[paste(label,age,sep="_")]] <- rank(y[use],ties.method="average")/length(use)
  }
  ranks[[paste0(label,"_shift")]] <- ranks[[paste0(label,"_P21")]]-ranks[[paste0(label,"_P7")]]
}
scores <- cbind(d[use,.(landmark,chrom)],as.data.table(ranks))
print(head(scores[,.(landmark,H3K36me3_adj_P7,H3K36me3_adj_P21,H3K36me3_adj_shift)]))
write_precise(scores,file.path(out,"normal_ranks.tsv.gz"))
saveRDS(scores,file.path(out,"normal_ranks.rds"))

# 29sp16.3  Within each panel, hold the panel ranks fixed during omissions ----
# This is a leave-one-chromosome correlation of already ranked
# observations. Re-ranking after each omission would alter ties
# and the estimand. The library data had been examined earlier.
observed <- cbind(d[use,],as.data.table(ranks))
populations <- list(all=rep(TRUE,nrow(observed)),training=!observed$held,holdout=observed$held)
summaries <- omitted <- list()
for (scope in names(populations)) {
  x <- observed[which(populations[[scope]])]
  predictors <- names(ranks)
  ref_rank <- apply(x[,..predictors],2L,rank)
  mark_rank <- apply(x[,..adult_fields],2L,rank)
  groups <- sort(unique(x$chrom),method="radix")
  current <- as.vector(cor(ref_rank,mark_rank))
  values <- vapply(groups,function(chr) {
    i <- which(x$chrom!=chr)
    as.vector(cor(ref_rank[i,],mark_rank[i,]))
  },numeric(length(current)))
  n <- ncol(values)
  width <- qt(.975,n-1L)*sqrt(rowSums((values-rowMeans(values))^2)*(n-1L)/n)
  key <- data.table(scope,reference=rep(predictors,length(adult_fields)),mark=rep(adult_fields,each=length(predictors)))
  summaries[[scope]] <- cbind(key,n=nrow(x),n_chrom=n,rho=current,low=current-width,high=current+width,
                         minimum=apply(values,1L,min),maximum=apply(values,1L,max))
  omitted[[scope]] <- cbind(key,as.data.table(values))
}
results <- rbindlist(summaries)
print(results[scope=="all" & mark=="me3_d" & endsWith(reference,"adj_shift")])
write_precise(results,file.path(out,"laas_correlations.tsv"))
write_precise(rbindlist(omitted,fill=TRUE),file.path(out,"normal_omissions.tsv.gz"))
cat("Saved",nrow(results),"rank associations in",out,"\n")
