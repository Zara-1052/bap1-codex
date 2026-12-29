# 85_region_review/section_85r07_empty_RNA_bins.R
# Can a bin with zero reads in every library acquire a spurious direction?
# Unit: a 25 kb bin and its 14 individual nuclear RNA libraries.
# Inputs: 34a–b counts and scaled CPMs, 03 compartment values, 80f regional
#          quantities and 85r04 independent recomputation.
# Outputs: 85_region_review/tables/{empty_rna.tsv.gz,rna_roundoff.tsv,
#          zero_signs.tsv,pc_roundoff.tsv} and ties.rds
# Working directory: research/R
# Rscript 85_region_review/section_85r07_empty_RNA_bins.R

suppressPackageStartupMessages({
  library(dplyr)
  library(edgeR)
})
source("85_region_review/regional_measurements.R")
data.table::setDTthreads(1L)
folder <- "34_regional/tables"
counts <- data.table::fread(file.path(folder,"rna_bin_counts.tsv.gz"),data.table=FALSE)
lookup <- read.delim(file.path(folder,"rna_bin_library_map.tsv"))
matched <- read_review("activity")
panel <- regional_data()
prior <- 2
loc <- function(x) sprintf("%s:%d-%d",x$chrom,x$start,x$end)
j <- match(loc(panel),loc(counts))
stopifnot(!anyNA(j),!anyDuplicated(j),!anyDuplicated(loc(counts)),identical(loc(panel),loc(matched)))
values <- as.matrix(counts[j,lookup$te_sample])
empty <- rowSums(values)==0L
stopifnot(identical(as.vector(empty),panel$cov_count==0))

# 1. Reproduce the 34b TMM normalization. For library size L and
# mean effective size A, the scaled prior count is 2L/A. If the
# observed count is zero, the CPM is (2L/A)*1e6 / (L + 4L/A).
# The L cancels exactly. This establishes a tie without an epsilon.
y <- DGEList(values,group=factor(lookup$condition,levels=c("ctrl","mut")))
fit <- calcNormFactors(y,method="TMM")
sizes <- fit$samples$lib.size*fit$samples$norm.factors
log_cpm <- cpm(fit,log=TRUE,prior.count=prior)
constant <- log2(prior*1e6/(mean(sizes)+2*prior))
ctl <- which(lookup$condition=="ctrl")
mut <- which(lookup$condition=="mut")
difference <- rowMeans(log_cpm[,mut]-log_cpm[,ctl])
stopifnot(max(abs(difference-panel$cov_change))<1e-10,
          max(abs(log_cpm[empty, ]-constant))<1e-12)
print(data.frame(sample=lookup$te_sample,log_cpm=log_cpm[which(empty)[1], ],
                 deviation=log_cpm[which(empty)[1], ]-constant))

# 2. Preserve the original signed statistic and the recomputation
# from printed columns. Reassign only proven zero-count ties. No
# inference about the absence of transcription follows from no reads.
fixed <- panel$cov_change
fixed[empty] <- 0
diagnostic <- data.frame(panel[regional_keys],valid=panel$valid,n=panel$cov_count,
                  reported=panel$cov_change,refit=difference,printed_means=matched$cov_change,exact=fixed)
print(head(diagnostic[empty, ]))
print(table(empty,sign(diagnostic$reported)!=sign(diagnostic$printed_means)))
write_precise(diagnostic[empty, ],file.path(region_tables,"empty_rna.tsv.gz"))

# 3. Compare the average PC1 in the two calculation orders at recorded
# resolution (thousandths per library). A zero integer sum establishes
# the tie independently of either sequence of floating-point sums.
records <- list()
corrected <- data.frame(panel[regional_keys],cov_change=fixed)
for (age in c("P13","adult")) {
  measured <- read.delim(file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz")))
  id <- match(loc(panel),loc(measured))
  stopifnot(!anyNA(id),!anyDuplicated(id))
  xr <- as.matrix(measured[id,c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))])
  ticks <- round(1000*xr)
  stopifnot(max(abs(ticks-1000*xr))<1e-8)
  sum_pc <- rowSums(ticks)
  field <- paste0(age,"_meanpc")
  earlier <- panel[[field]]
  review <- matched[[field]]
  changed <- which(sign(earlier)!=sign(review) | sign(earlier)!=sign(sum_pc))
  stopifnot(all(sum_pc[changed]==0))
  records[[age]] <- data.frame(panel[changed,regional_keys],age,
             earlier=earlier[changed],review=review[changed],integer_sum=sum_pc[changed])
  earlier[sum_pc==0] <- 0
  corrected[[field]] <- earlier
}
pc <- bind_rows(records)
print(pc)
write_precise(pc,file.path(region_tables,"pc_roundoff.tsv"))
saveRDS(corrected,file.path(region_tables,"ties.rds"))

# 4. Recalculate sign counts, rank order and both correlations on
# the eligible bins. The 85r04 arithmetic check itself does not
# replace the features in the historical fits.
groups <- list(all=rep(TRUE,nrow(panel)),valid=panel$valid,pilot=panel$valid & complete.cases(panel[pilot_fields]))
signals <- c("cov_change","P13_meanpc","adult_meanpc")
summary <- statistics <- list()
for (key in names(groups)) for (field in signals) {
  i <- groups[[key]]
  a <- panel[[field]][i]
  b <- corrected[[field]][i]
  summary[[paste(key,field)]] <- data.frame(cohort=key,field,n=sum(i),negative_before=sum(a<0),
              negative_after=sum(b<0),positive_before=sum(a>0),positive_after=sum(b>0),
              changed_sign=sum(sign(a)!=sign(b)),changed_rank=sum(rank(a)!=rank(b)))
  for (k in c("adult_T","adult_share","all_CAC_diff","adult_ub_raw")) {
    v <- panel[[k]][i]
    ok <- is.finite(v)
    statistics[[paste(key,field,k)]] <- data.frame(cohort=key,field,outcome=k,n=sum(ok),
       before=cor(a[ok],v[ok]),after=cor(b[ok],v[ok]),
       rank_before=cor(a[ok],v[ok],method="spearman"),rank_after=cor(b[ok],v[ok],method="spearman"))
  }
}
changes <- bind_rows(summary)
print(changes)
write_precise(changes,file.path(region_tables,"zero_signs.tsv"))
write_precise(bind_rows(statistics),file.path(region_tables,"rna_roundoff.tsv"))
cat(sum(empty),"empty bins and",nrow(pc),"PC1 checks saved in",region_tables,"\n")
