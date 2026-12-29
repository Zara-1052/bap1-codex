# 63_chromatin_identity/section_63o_atac_null.R
# Is the ATAC_mut1 contrast unusual relative to other genomic locations?
# Unit    One autosomal locus with a core and two promoter-free flanks.
# Inputs  63n 36,000 ATAC observations and 63m paired counts at Bap1.
# Outputs 63_chromatin_identity/null/{atac_summary,atac_thresholds,atac_observed}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63o_atac_null.R

source("shared/precision.R")
source("63_chromatin_identity/null_counts.R")
source("63_chromatin_identity/fisher_comparisons.R")
out <- "63_chromatin_identity/null"
d <- read.delim(file.path(out,"atac_null.tsv.gz"))
paired <- read.delim("63_chromatin_identity/tables/paired_counts.tsv")
data.table::setDTthreads(1L)
ctrl <- paste0("ATAC_ctrl",1:6)
mut <- paste0("ATAC_mut",1:6)
core <- null_matrix(d,"core")
flank <- null_matrix(d,"flankB")
control_core <- rowSums(core[,ctrl])
control_flank <- rowSums(flank[,ctrl])

# 1. The historical thresholds were rounded, strand-aware sample
# odds ratios. Calibrate those exact thresholds first, then show
# what changes with a common pseudocount and duplicate convention.
observed <- list()
for (key in c("st","ns")) {
  target <- locus_pair(paired,mut[1],key,"B")
  for (arm in c("controls","mutants")) {
    ref <- locus_pair(paired,if (arm=="controls") ctrl else mut[-1],key,"B")
    observed[[paste(key,arm)]] <- data.frame(key,arm,x=target[1],y=target[2],a=ref[1],b=ref[2],
      sample_or=(target[1]/target[2])/(ref[1]/ref[2]),smooth=smoothed_ratio(target[1],target[2],ref[1],ref[2]),
      row.names=NULL)
  }
}
observed <- do.call(rbind,observed)
print(observed)
write_precise(observed,file.path(out,"atac_observed.tsv"))

# 2. For all twelve libraries, remove the target from both reference
# definitions. Half a count in each cell keeps the log ratio finite.
# The approximate sampling variance supplies a denominator for the
# observed across-locus variance. The median is on the log2 scale.
use <- control_core>=60 & control_flank>=250
compare_null <- function(id,reference,group) {
  a <- core[use,id]+.5
  b <- flank[use,id]+.5
  c <- rowSums(core[use,group])+.5
  e <- rowSums(flank[use,group])+.5
  log_or <- log2((a/b)/(c/e))
  variance <- (1/a+1/b+1/c+1/e)/log(2)^2
  data.frame(library=id,reference=reference,n_loci=length(a),median_log2OR=median(log_or),
    sd_log2OR=sd(log_or),mean_binomial_sd=mean(sqrt(variance)),
    dispersion_ratio=var(log_or)/mean(variance),
    frac_OR_ge_3.08=mean(log_or>=log2(3.08)),frac_OR_le_0.587=mean(log_or<=log2(.587)),
    z_ge_bap1_mut1_vs_mut=mean((log_or-median(log_or))/sd(log_or)>=(log2(3.08)-median(log_or))/sd(log_or)))
}
summary <- do.call(rbind,lapply(c(ctrl,mut),function(id) {
  own <- if (id %in% ctrl) ctrl else mut
  rbind(compare_null(id,"own_label_loo",setdiff(own,id)),
        compare_null(id,"controls_loo",setdiff(ctrl,id)))
}))
print(subset(summary,library=="ATAC_mut1"))
write_precise(summary,file.path(out,"atac_summary.tsv"))

# 3. Compare the target library with both references at three depth
# cutoffs. The original low and high tails are evaluated independently.
vs_mut <- smoothed_ratio(core[,mut[1]],flank[,mut[1]],rowSums(core[,mut[-1]]),rowSums(flank[,mut[-1]]))
vs_ctrl <- smoothed_ratio(core[,mut[1]],flank[,mut[1]],control_core,control_flank)
locations <- data.frame(locus=as.integer(rownames(core)),control_core,control_flank,vs_mut,vs_ctrl)
write_precise(locations,file.path(out,"atac_mut1_by_locus.tsv.gz"))
cutoffs <- data.frame(core=c(120,100,60),flank=c(500,400,250))
high <- with(observed,smooth[key=="ns" & arm=="mutants"])
low <- with(observed,smooth[key=="ns" & arm=="controls"])
thresholds <- do.call(rbind,lapply(seq_len(nrow(cutoffs)),function(i) {
  keep <- control_core>=cutoffs$core[i] & control_flank>=cutoffs$flank[i]
  m <- log2(vs_mut[keep])
  c <- log2(vs_ctrl[keep])
  data.frame(cutoffs[i,],n=sum(keep),mutant_median=2^median(m),
    mutant_fraction=mean(m>=log2(3.08)),mutant_extreme=sum(m>=log2(3.08)),
    control_median=2^median(c),control_fraction=mean(c<=log2(.587)),control_extreme=sum(c<=log2(.587)),
    ns_mut_cutoff=high,ns_mutant_extreme=sum(m>=log2(high)),
    ns_ctrl_cutoff=low,ns_control_extreme=sum(c<=log2(low)))
}))
print(thresholds)
write_precise(thresholds,file.path(out,"atac_thresholds.tsv"))
cat("Saved all leave-one-out and threshold results to",out,"\n")
