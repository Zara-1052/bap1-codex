# 67_snp_blocks/section_67r3b_shared_support.R
# Do windows with abundant mismatches also carry a non-B6 dosage call?
# Unit    One library's run of elevated mismatch rates, matched to 1 Mb dosage measurements.
# Inputs  67r3 mismatch runs, 67g2 reconstructed calls and the supplied shared-site depths.
# Outputs 67_snp_blocks/redteam/{redteam_block_comparison,run_support,run_policy,run_by_ratio}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67r3b_shared_support.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- "67_snp_blocks/redteam"
recorded <- read_review(file.path(out,"haplotype_blocks_by_library.tsv"))
consecutive <- read_review(file.path(out,"haplotype_consecutive.tsv"))
weights <- read_review("../reviews/opus_audit/snp_blocks/results/windows.tsv.gz")
scores <- read_review("67_snp_blocks/from_scores/dosage_paths.tsv.gz")
data.table::setDTthreads(1L)

# 1. The original reassessment required at least ten reads at SNPs
# carried by six or more of the eleven classical strains. The Viterbi
# path continues even if those reads are absent.
stopifnot(identical(weights$lib,scores$lib),identical(mb_key(weights),mb_key(scores)))
scores$measured <- weights$shared_site_reads>=10
by_library <- split(scores,paste(scores$lib,scores$chrom))

# 2. Two distinct choices matter. A run may bridge an omitted 1 Mb
# window, and unscored dosage rows were counted as negatives in the
# published fraction. Show both denominators for both segmentations.
measure_support <- function(blocks) {
  do.call(rbind,lapply(seq_len(nrow(blocks)),function(i) {
    b <- blocks[i,]
    d <- by_library[[paste(b$lib,b$chrom)]]
    d <- d[d$mb>=b$start_mb & d$mb<b$end_mb,]
    called <- d$dose[d$measured]
    positive <- sum(called>0)
    data.frame(b[c("lib","chrom","start_mb","end_mb")],rt_median_oe=b$median_oe,
       windows_scored=length(called),windows_present=nrow(d),nonB6=positive,
       frac_nonB6=if (length(called)) positive/nrow(d) else NA_real_,
       frac_scored=if (length(called)) positive/length(called) else NA_real_,
       mean_dose=if (length(called)) mean(called) else NA_real_)
  }))
}
first <- measure_support(recorded)
second <- measure_support(consecutive)
historical <- first[setdiff(names(first),c("windows_present","nonB6","frac_scored"))]
write_precise(historical,file.path(out,"redteam_block_comparison.tsv"))
all <- rbind(data.frame(policy="recorded",first),data.frame(policy="consecutive",second))
print(subset(all,chrom=="chr5" & start_mb>=89 & end_mb<=104))
write_precise(all,file.path(out,"run_support.tsv"))

# 3. Compare the count reaching 50 percent, before and after each
# change. The descriptive strength strata use right-closed endpoints.
summary <- grouped <- list()
for (policy in c("recorded","consecutive")) {
  d <- all[all$policy==policy,]
  for (choice in c("frac_nonB6","frac_scored")) {
    v <- d[[choice]]
    name <- paste(policy,choice)
    summary[[name]] <- data.frame(policy,denominator=choice,runs=nrow(d),scored=sum(is.finite(v)),
      majority=sum(v>=.5,na.rm=TRUE),mean_fraction=mean(v,na.rm=TRUE))
    labels <- cut(d$rt_median_oe,c(0,5,10,20,1000))
    grouped[[name]] <- do.call(rbind,lapply(levels(labels),function(group) {
      x <- v[which(labels==group & is.finite(v))]
      data.frame(policy,denominator=choice,group,n=length(x),mean=mean(x),sd=sd(x),
                 minimum=min(x),q25=quantile(x,.25),median=median(x),q75=quantile(x,.75),
                 maximum=max(x),row.names=NULL)
    }))
  }
}
final <- do.call(rbind,summary)
print(final)
write_precise(final,file.path(out,"run_policy.tsv"))
write_precise(do.call(rbind,grouped),file.path(out,"run_by_ratio.tsv"))
cat("Saved all run and denominator comparisons in",out,"\n")
