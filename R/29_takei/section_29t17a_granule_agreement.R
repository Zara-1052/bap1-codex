# 29_takei/section_29t17a_granule_agreement.R
# Do the two granule mRNA labels give consistent genomic profiles?
# Unit    A fully supported region in both cell groups in both mice.
# Inputs  29t09 image profiles by label and replicate, 29t11–12 complete bins.
# Outputs 29_takei/tables/transfer/ granule_eligibility.tsv,
#         takei_granule_coverage.tsv and takei_granule_agreement.tsv.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t17a_granule_agreement.R

library(data.table)
setDTthreads(1L)
source("29_takei/granule_comparisons.R")
out <- transfer
regions <- supported_regions("median")
groups <- granule_profiles(regions$bin_id)
min_spots <- 30L
min_cells <- 10L

# 29t17a.1  Require every profile to meet both coverage cutoffs ----
# Neither a region with many spots from too few nuclei nor a group
# missing in one mouse contributes to the four-way comparison.
eligibility <- regions[,.(bin_id,chrom)]
coverage <- list()
for (name in names(groups)) {
  x <- groups[[name]]
  use <- x$spots>=min_spots & x$cells>=min_cells
  eligibility[,(paste0("rep",sub(" ","_cluster",name))) := use]
  coverage[[name]] <- x[,.(rep=rep[1L],leiden=leiden[1L],bins=.N,usable=sum(use),
     min_spots=min(spots),med_spots=median(as.numeric(spots)),min_cells=min(cells),
     med_cells=median(as.numeric(cells)))]
}
eligibility[,shared:=rowSums(.SD)==4L,.SDcols=3:6]
qc <- rbindlist(coverage)
qc[,shared_bins:=sum(eligibility$shared)]
print(qc)
print(eligibility[shared==FALSE])
write_precise(eligibility,file.path(out,"granule_eligibility.tsv"))
write_precise(qc,file.path(out,"takei_granule_coverage.tsv"))

# 29t17a.2  Distinguish within-tissue, replicate and cross-label agreement ----
# For each of the nine primary channels compare medians, spot means
# and equal-cell means. Both orientations of a comparison are retained.
shared <- eligibility[shared==TRUE,bin_id]
groups <- granule_profiles(shared)
agreement <- list()
for (method in names(summaries)) {
  values <- lapply(groups,profile_matrix,method=method)
  for (marker in primary_channels) for (r in 1:2) for (cluster in 0:1) {
    y <- values[[paste(r,cluster)]][,marker]
    alternatives <- list(replicate=c(3L-r,cluster),same_tissue=c(r,1L-cluster),cross=c(3L-r,1L-cluster))
    for (test in names(alternatives)) {
      other <- alternatives[[test]]
      z <- values[[paste(other,collapse=" ")]][,marker]
      agreement[[length(agreement)+1L]] <- data.table(summary=method,marker=marker,rep=r,leiden=cluster,
        other_rep=other[1L],other_leiden=other[2L],pair=test,n=length(y),
        spearman=cor(y,z,method="spearman"),pearson=cor(y,z))
    }
  }
}
correlations <- rbindlist(agreement)
print(correlations[summary=="median" & pair=="replicate" & rep==1L,.(marker,leiden,spearman,pearson)])
write_precise(correlations,file.path(out,"takei_granule_agreement.tsv"))
cat("Saved",nrow(correlations),"correlations across",length(shared),"shared bins in",out,"\n")
