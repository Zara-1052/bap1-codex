# 94_chipseeker/workbook_measures.R
# Results computed from the original annotation column, using one row
# per full peak. No reannotated category is used to define these groups.
source("94_chipseeker/population.R")
features <- c("Promoter","ExonUTR","Intron","Distal")
classes <- c("up","down","unchanged")
workbook_rows <- readRDS(file.path(table_dir,"workbook_rows.rds"))
peak_sample <- function(label,wider=FALSE,drop=FALSE) {
  d <- workbook_rows[[label]]
  if (wider) d$cat <- d$cat3
  keep <- d$primary & !(drop & d$flagged)
  stopifnot(all(d$cat[keep] %in% features),all(d$cls[keep] %in% classes))
  d[keep,c("row","seqnames","cls","cat","Fold","peak_width")]
}
# The first row of a group is the estimate with all chromosomes.
# Label each chromosome omitted so the two ages can be paired explicitly.
feature_distributions <- function(d) {
  cross <- table(factor(d$cls,levels=classes),factor(d$cat,levels=features),
                 factor(d$seqnames,levels=primary))
  stopifnot(sum(cross)==nrow(d),all(apply(cross,3,sum)>0L))
  total <- apply(cross,c(1,2),sum)
  counts <- c(list(full=total),setNames(lapply(primary,function(ch) total-cross[,,ch]),primary))
  share <- lapply(counts,function(z) z/rowSums(z))
  list(counts=counts,share=share)
}
# Every statistic in these comparisons has one estimate and a complete
# vector of twenty deletions. The normal approximation uses 1.96.
genomic_effect <- function(label,quantity,values) {
  stopifnot(identical(names(values),c("full",primary)),all(is.finite(values)))
  limits <- chrom_interval(unname(values["full"]),values[primary])
  data.frame(label,quantity,est=limits[1],lo=limits[2],hi=limits[3],
             as.data.frame(t(values[primary])),row.names=NULL)
}
# The original reviewer added one half in each cell. Here the independent
# analysis takes the natural logarithm of the raw odds ratio.
raw_log_odds <- function(counts,direction) {
  yes <- rownames(counts)==direction
  a <- sum(counts[yes,"Promoter"])
  b <- sum(counts[!yes,"Promoter"])
  c <- sum(counts[yes,colnames(counts)!="Promoter"])
  d <- sum(counts[!yes,colnames(counts)!="Promoter"])
  log(a*d/(b*c))
}
share_gap <- function(shares,category,a,b) {
  vapply(shares,function(z) 100*z[a,category]-100*z[b,category],numeric(1))
}
composition_gap <- function(shares,a,b) {
  vapply(shares,function(z) sum(abs(z[a,]-z[b,]))/2,numeric(1))
}
