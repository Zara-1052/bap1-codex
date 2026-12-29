# 90_genotype/section_90m_rna_retention.R
# Do exon depth and the recombination-specific junction support the same labels?
# Unit  one nuclear RNA library with a stage-specific reference
# Inputs  RNA counts from 90j, independent BAM estimates from 12b and 90k
# Outputs  90_genotype/tables/{rna_retention,rna_provisional,rna_continuous,
#          rna_against_bam,control_junction_limits}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90m_rna_retention.R

source("90_genotype/rna_words.R")
source("90_genotype/pool_scenarios.R")
out <- "90_genotype/tables"
counts <- fread(file.path(out,"rna_counts.tsv"))
aligned <- fread("12_splicing/tables/bap1_deletion_per_library.tsv")
star <- fread(file.path(out,"star_junctions.tsv"))
observed <- fread(file.path(out,"star_depth.tsv"))
dna_rho <- c(adult=.218,p12=.274)
words_per_read <- 101L-25L+1L
focus <- "RNAseqLateCtrl6"

# 90m.1  Inspect the deletion in one control --------------------------------
# For RNA use the geometric mean of other controls' exon ratios. In DNA
# we used a pooled ratio of sums. Here no single highly expressed library
# should dominate the reference. Keep the focal control in the SD estimate.
example <- counts[stage=="adult" & condition=="ctrl"]
ref <- example[library!=focus]
log_ratio <- log(example$floxed_vs_other_depth)
cat("Exon retention",example[library==focus,floxed_vs_other_depth]/exp(mean(log(ref$floxed_vs_other_depth))),
    "control log SD",sd(log_ratio),"\n")

# 90m.2  Evaluate exon retention and a one-allele scenario -------------------
# One read contributes up to 77 overlapping 25-mers. This gives approximate
# read counts, not independently observed fragment totals. The Poisson
# term, between-control variance and variance of the control mean all enter.
rna_estimate <- function(x) {
    x <- copy(x)
    x[,`:=`(log_ratio=log(floxed_vs_other_depth),ctrl=condition=="ctrl")]
    x[,`:=`(control_log_sd=sd(log_ratio[ctrl]),controls=sum(ctrl)-ctrl,
             reference=(sum(log_ratio[ctrl])-log_ratio*ctrl)/(sum(ctrl)-ctrl),
             pooled_labelled_mut_retention=exp(mean(log_ratio[!ctrl])-mean(log_ratio[ctrl])),
             mut_odds=sum(junc_5_13_reads[!ctrl])/sum(junc_5_6_reads[!ctrl])),by=stage]
    x[,retention:=exp(log_ratio-reference)]
    x[,se_log:=sqrt(control_log_sd^2+words_per_read/floxed_kmer_hits+
                             words_per_read/other_kmer_hits+control_log_sd^2/controls)]
    x[,`:=`(ret_lo=retention*exp(-1.96*se_log),ret_hi=retention*exp(1.96*se_log))]
    x[,scenarios_not_excluded:=mapply(function(r,se,rho) {
        values <- retention_scenarios(rho)[c("intact","single_het_cre","recombined")]
        paste(names(values)[abs(log(r/values))<=1.96*se],collapse=";")
    },retention,se_log,pooled_labelled_mut_retention)]

    # Let the relative stability of the two transcripts be k. The mutant
    # odds equal k*r/(1-r), with r borrowed from the DNA pools. A single
    # floxed allele would give r/2, all else equal.
    x[,r:=1-unname(dna_rho[stage])]
    x[,stability:=mut_odds*(1-r)/r]
    x[,het_odds:=stability*(r/2)/(1-r/2)]
    x[,het_expected_5_13_reads:=het_odds*junc_5_6_reads]
    x[,p_observed_or_fewer_5_13_if_het:=ppois(junc_5_13_reads,het_expected_5_13_reads)]
    x[,`:=`(assay="nuclear_RNA",stage=ifelse(stage=="adult","adult","P11_P12"),
            label=ifelse(ctrl,"control","mutant"))]
    x[aligned,on=.(library=sample),`:=`(bam_floxed_vs_other_depth=i.floxed_vs_other_depth,
           bam_junction_5_13_fragments=i.junction_5_to_13_distinct_BAM_fragments)]
    x
}
continuous <- rna_estimate(counts)
# The historical summary read the earlier five-significant-digit ratios.
# Compare the published release to an unrounded end-to-end calculation.
release <- copy(counts)
release[,`:=`(floxed_vs_other_depth=reported(floxed_vs_other_depth,5),
              frac_5_13_of_exon5_out=reported(frac_5_13_of_exon5_out,5))]
rates <- rna_estimate(release)
previous <- rna_estimate(release[library!="RNAseqEarlyMut2"])
print(rates[,.(mutant_odds=mut_odds[1],control_sd=control_log_sd[1],
              observed=sum(junc_5_13_reads),het_odds=het_odds[1]),by=stage])
write_precise(continuous,file.path(out,"rna_continuous.tsv"))
write_precise(rates,file.path(out,"rna_retention.tsv"))
write_precise(previous,file.path(out,"rna_provisional.tsv"))

# 90m.3  Compare with aligned bases and distinct supporting query names ------
# The published comparison read both ratios at four significant digits.
agreement <- function(x,y) {
    test <- cor.test(log(x),log(y),method="pearson")
    list(r=unname(test$estimate),p=test$p.value,max_log_gap=max(abs(log(x)-log(y))))
}
compare <- rates[stage=="adult",.(library,condition,kmer=reported(floxed_vs_other_depth),
          bam=reported(bam_floxed_vs_other_depth),read_count=junc_5_13_reads,
          fragment_count=bam_junction_5_13_fragments)]
comparison <- rbindlist(list(release=compare[,agreement(kmer,bam)],
         continuous=continuous[stage=="adult",agreement(floxed_vs_other_depth,bam_floxed_vs_other_depth)]),
         idcol="inputs")
print(comparison)
print(compare[,.(reads=sum(read_count),fragments=sum(fragment_count)),by=condition])
write_precise(comparison,file.path(out,"rna_against_bam.tsv"))
write_precise(compare,file.path(out,"rna_read_units.tsv"))

# 90m.4  Compare two detectors without making a genotype call ----------------
# The STAR check used r=.78. Also show the mixed calculation in the note,
# which applies rounded RNA word odds to STAR's canonical junction count.
limits <- merge(rates[stage=="adult" & ctrl==TRUE,
    .(library,control_log_sd,retention,junc_5_6_reads,het_odds,
      mutant_expected=mut_odds*junc_5_6_reads,p_zero_kmer=p_observed_or_fewer_5_13_if_het)],
    star[ctrl==TRUE,.(library,sj5_6_unique,p_zero_if_het,p_zero_if_mut)],by="library",all=TRUE)
limits[observed,on="library",pooled_depth:=i.retention]
limits[,p_zero_mixed:=exp(-round(het_odds,2)*sj5_6_unique)]
# Approximate likelihood ratio from the note. A log-Normal depth term
# centered at 1 or (1+.33)/2 is multiplied by the probability of zero
# skips. Independence of the two terms is unverified for these same reads.
limits[,distance_sd:=log(pooled_depth)/.23]
limits[,depth_lr:=dnorm(log(pooled_depth),0,.23)/dnorm(log(pooled_depth),log((1+.33)/2),.23)]
limits[,`:=`(intact_over_het_kmer=depth_lr/p_zero_kmer,intact_over_het_star=depth_lr/p_zero_if_het)]
print(limits[library==focus])
write_precise(limits,file.path(out,"control_junction_limits.tsv"))
cat("Saved final and provisional RNA estimates in",out,"\n")
