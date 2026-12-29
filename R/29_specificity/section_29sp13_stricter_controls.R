# 29_specificity/section_29sp13_stricter_controls.R
# Does the apparent assay difference depend on permitting any RNA alignments?
# Unit    a quiet window under each of three RNA filters, or a fixed active-site control
# Inputs  29sp12 RNA, SEACR, DiffBind and common profile table
# Outputs 29_specificity/tables/ strict ratios, correlation, peak and gradient tables
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp13_stricter_controls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_specificity/tables"
d <- fread(file.path(out,"specificity_strict_regions.tsv.gz"))
controls <- list(full=rep(TRUE,nrow(d)),no_unique=d$unique==0L,no_read=d$any==0L)
scales <- c(ctrl="CUT",mut="CUT",P21="IP",P7="IP")
target <- c("H3K36me3","H3K36me2")
reference <- c("ctrl_H3K27me3_CUT","mut_H3K27me3_CUT","P21_H3K27me3_IP",
               "P21_H3K27me3_adj","P7_H3K27me3_adj")
subsets <- c("quiet","both_upper_quartile","wt_high","wt_low","p21_high","p21_low")
positive <- c("expressed_3","both","new_only","ring_only")

# 29sp13.1  Compare the RNA-poor profiles before defining a K36 gradient ----
# Rank the P21 H3K27me3 IP only among intervals surviving each
# filter. The denominator remains the same transcribed 3′ segment.
ratios <- corr <- peak <- curves <- membership <- list()
for (filter in names(controls)) {
  keep <- d$quiet & controls[[filter]]
  q <- d[keep]
  cut <- quantile(q$P21_H3K27me3_IP,(1:9)/10,names=FALSE)
  decile <- findInterval(q$P21_H3K27me3_IP,cut,left.open=TRUE)+1L
  membership[[filter]] <- data.table(region=q$key,decile)
  for (stage in names(scales)) for (mark in target) {
    field <- paste(stage,mark,scales[[stage]],sep="_")
    score <- q[[field]]
    y <- d[[field]][d$expressed_3]
    avg <- mean(y)
    key <- data.table(strict=filter,cohort=stage,mark=mark)
    for (other in reference) {
      rho <- cor(score,q[[other]],method="spearman")
      corr[[length(corr)+1L]] <- cbind(key,K27=other,n=nrow(q),rho=rho)
    }
    for (j in 1:10) {
      hit <- decile==j
      curves[[length(curves)+1L]] <- cbind(key,decile=j,n=sum(hit),
            K27=mean(q$P21_H3K27me3_IP[hit]),K36=mean(score[hit]),reference=avg,
            relative=mean(score[hit])/avg)
    }
    for (label in subsets) {
      z <- score[q[[label]]]
      ratios[[length(ratios)+1L]] <- cbind(key,subset=label,n=length(z),mean=mean(z),ref_mean=avg,
                             ratio_of_means=mean(z)/avg,ratio_of_medians=median(z)/median(y))
    }
  }

  # 29sp13.2  Count peak support in each subset ----
  # Apply stricter RNA exclusions only to quiet controls. Peak
  # centers from DiffBind and intersecting SEACR intervals need
  # not count the same positions.
  for (label in c(subsets,if (filter=="full") positive)) {
    admissible <- if (label %in% positive) d[[label]] else keep & d[[label]]
    z <- d[admissible]
    for (gt in c("ctrl","mut")) {
      p <- z[[paste0(gt,"_peaks")]]
      peak[[length(peak)+1L]] <- data.table(strict=filter,gt=gt,subset=label,n=nrow(z),
        one=sum(p>=1),two=sum(p>=2),three=sum(p>=3),five=sum(p>=5),
        has_DBA=sum(z$n_k36me3_summits>0),n_summits=sum(z$n_k36me3_summits),
        sum_pooled_scores=sum(z[[paste0(gt,"_dba_sum")]]))
    }
  }
}
summary <- rbindlist(ratios)
print(summary[subset=="both_upper_quartile" & mark=="H3K36me3",
       .(strict,cohort,n,ratio_of_means,ratio_of_medians)])
write_precise(summary,file.path(out,"specificity_strict_ratios.tsv.gz"))
write_precise(rbindlist(corr),file.path(out,"specificity_strict_correlations.tsv.gz"))
write_precise(rbindlist(peak),file.path(out,"specificity_strict_peaks.tsv.gz"))
write_precise(rbindlist(curves),file.path(out,"specificity_P21_gradients.tsv.gz"))
write_precise(rbindlist(membership,idcol="strict"),file.path(out,"strict_deciles.tsv.gz"))
cat("Saved",nrow(summary),"RNA-filter comparisons in",out,"\n")
