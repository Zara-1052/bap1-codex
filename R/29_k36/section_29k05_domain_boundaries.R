# 29_k36/section_29k05_domain_boundaries.R
# Is H3K36me2 increased near H3K27me3 domain edges across all peaks or only among significant calls?
# Unit    each H3K36me2 peak, overlapping either 5 kb outer flank or outside both
# Inputs  29k04 source paths, K36me2 DiffBind calls and the laboratory late H3K27me3 BED
# Outputs 29_k36/tables/legacy/ all boundary assignments, comparisons at both coordinate conventions and their differences
# From research/R in mariner_env run
# Rscript 29_k36/section_29k05_domain_boundaries.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
source("shared/decimal_input.R")
out <- "29_k36/tables/legacy"
inputs <- fread(file.path(out,"old_paths.tsv"))
reference <- read_intervals(inputs[key=="me3_reference",path])
peaks <- as.data.table(tsv_decimal(inputs[key=="me2",path],c("seqnames","start","end","Fold","FDR")))
setnames(peaks,"seqnames","chrom")
peaks[,c("source_row","start"):=list(.I,start-1L)]

# 29k05.1  Match the older GRanges construction ----
# The lab treated the first BED coordinate as one-based. Convert this
# interpretation to a half-open interval by subtracting one from
# the left edge. A second calculation retains the numerical BED start.
# The peak can overlap both the interior and the outside of a domain.
classify_boundary <- function(shift) {
  internal <- reference[,.(chrom,start=start+shift,end)]
  before <- internal[,.(chrom,start=start-5000L,end=start)]
  after <- internal[,.(chrom,start=end,end=end+5000L)]
  data.table(edge=touching(peaks,rbind(before,after))>0L,inside=touching(peaks,internal)>0L)
}
legacy <- classify_boundary(-1L)
bed <- classify_boundary(0L)
peaks[,c("edge","inside","bed_edge","bed_inside"):=list(legacy$edge,legacy$inside,bed$edge,bed$inside)]
print(peaks[FDR<.05,.N,by=.(edge,inside)])
print(peaks[,.(edge_changes=sum(edge!=bed_edge),interior_changes=sum(inside!=bed_inside))])
write_precise(peaks,file.path(out,"boundary_positions.tsv.gz"))

# 29k05.2  Repeat with all tested peaks and with no peak overlap ----
# Use the asymptotic rank test with tie correction and continuity
# correction. A large sample can support a tiny median separation.
boundary_summary <- function(flag) {
  d <- cbind(peaks[,.(Fold,FDR)],flag)
  cohorts <- list(sig=d$FDR<.05,all=rep(TRUE,nrow(d)),without_peak_overlap=!d$inside)
  results <- lapply(cohorts,function(use) {
    x <- d[use]
    test <- wilcox.test(x[edge==TRUE,Fold],x[edge==FALSE,Fold],exact=FALSE,correct=TRUE)
    x[,.(n=.N,positive=sum(Fold>0),negative=sum(Fold<0),median=median(Fold),
          mean=mean(Fold),p25=quantile(Fold,.25),p75=quantile(Fold,.75),overlap_peak=sum(inside),
          legacy_mann_whitney=test$p.value),by=edge]
  })
  rbindlist(results,idcol="which")
}
reported <- boundary_summary(legacy)
standard <- boundary_summary(bed)
print(reported)
print(standard)
write_precise(reported,file.path(out,"old_boundary.tsv"))
write_precise(standard,file.path(out,"bed_boundary.tsv"))
changed <- merge(reported,standard,by=c("which","edge"),suffixes=c("_original","_bed"))
changed[,c("n_change","median_change"):=list(n_bed-n_original,median_bed-median_original)]
write_precise(changed,file.path(out,"boundary_changes.tsv"))
cat("Saved the significant, all and nonoverlapping tests under",out,"\n")
