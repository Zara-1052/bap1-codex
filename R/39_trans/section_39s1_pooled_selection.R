# 39_trans/section_39s1_pooled_selection.R
# How much of the apparent loss depends on the genotype-specific call?
# Unit  one adult trans pixel between two RING1B-positive anchor bins
# Inputs  39r1 measured overlap, 39p2 full-depth expectations, 39p3 raw counts
# Outputs  39_trans/tables/{pooled_pixels.tsv.gz,pooled_thresholds.tsv,
#          genotype_cutoffs.tsv,pooled_versions.tsv}
# Working directory  research/R. Rscript 39_trans/section_39s1_pooled_selection.R

source("39_trans/maps.R")
source("39_trans/pooled_counts.R")
sites <- fread(file.path(out,"anchor_states.tsv.gz"))
maps <- readRDS(file.path(out,"source_bins.rds"))
totals <- fread(file.path(out,"chromosome_expected.tsv"))
depth <- fread(file.path(out,"raw_depth.tsv"))
thresholds <- c(10,15,20,25,30,40,60)

# 39s1.1  Count the unobserved pairs as zero in each eligible library ----
# Calling a pair in either group can select an unusually large value in
# that group. Start again before either call and include all opportunities
# with RING1B at both ends, independent of the control contact count.
ids <- sites[adult_anchor == TRUE & ring_control == TRUE,bin_id]
pairs <- CJ(i=ids,j=ids)[i<j]
pairs <- pairs[sites$chrom[i+1L] != sites$chrom[j+1L]]
for (g in c("ctrl","mut")) {
    path <- file.path(out,"prepared",paste0("adult_",g,".rds"))
    stored <- readRDS(path)$pixels
    count <- stored[pairs,on=.(bin1=i,bin2=j),count]
    set(pairs,j=paste0("c_",g),value=fifelse(is.na(count),0L,count))
}
pairs <- pooled_values(pairs,maps,totals)
print(pairs[, .N,by=.(valid,control_positive=c_ctrl>0,mutant_positive=c_mut>0)])
write_precise(pairs,file.path(out,"pooled_pixels.tsv.gz"))
valid <- pairs[valid == TRUE]

# 39s1.2  Select the same minimum pooled count in either direction --------
# The simple reference is the control share of total autosomal trans
# depth. The ratios below also account for chromosome and bin coverage.
control <- depth[id=="adult_ctrl",inter_sum]
mutant <- depth[id=="adult_mut",inter_sum]
levels <- rbindlist(lapply(thresholds,function(t) {
    selected <- valid[pooled >= t]
    cbind(data.table(pooled_min=t),summary_values(selected),depth_share_ctrl=control/(control+mutant))
}))
print(levels)
write_precise(levels,file.path(out,"pooled_thresholds.tsv"))
either <- valid[c_ctrl>=12 | c_mut>=12]
both <- valid[c_ctrl>=12 & c_mut>=12]
comparison <- rbindlist(lapply(list(either=either,both=both),summary_values),idcol="rule")
print(comparison)
write_precise(comparison,file.path(out,"genotype_cutoffs.tsv"))

# 39s1.3  Compare the earlier and current unions at similar support -------
# This is a comparison at neighboring thresholds. The chosen pixels
# still differ, so the ratio is descriptive rather than bias correction.
ring <- fread(file.path(out,"ring_selection.tsv"))[source == "adult_union"]
effects <- merge(ring[,.(policy,n_finite,median_log2,log2_ratio_sums,fraction_weaker,k=1L)],
          levels[pooled_min %in% c(15,20),.(pooled_min,n,median=median_log2,sum_ratio=log2_sum_OE,
                                          weaker=frac_weakened,k=1L)],by="k",allow.cartesian=TRUE)
effects[, `:=`(relative_median=median_log2/median,relative_sum=log2_ratio_sums/sum_ratio,
               excess_weaker=fraction_weaker-weaker,k=NULL)]
write_precise(effects,file.path(out,"pooled_versions.tsv"))
cat("Saved pooled and genotype-specific selection results in",out,"\n")
