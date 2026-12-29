# 94_chipseeker/section_94c09_width_adjustment.R
# Is a relative excess of promoter losses explained by the width of the tested peaks?
# Unit    A peak-level promoter or distal-intergenic indicator, clustered by chromosome.
# Inputs  94c05 full peaks and repaired summit windows at two promoter distances.
# Outputs 94_chipseeker/tables/{width_adjusted.tsv,width_models.rds,cluster_counts.tsv}.
# From research/R in mariner_env with two BLAS threads run
# Rscript 94_chipseeker/section_94c09_width_adjustment.R

source("94_chipseeker/population.R")
source("94_chipseeker/clustered_logit.R")
use <- subset(specifications,geometry %in% c("fullpeak","summit_1to1") & filter=="primary")
outcomes <- c("promoter_any","distal")
critical <- qnorm(.975)

# 1. The adjusted model asks about promoter location at a given
# full-peak width. It retains all classes. Broader intervals can
# intersect more features and may also reflect biological differences.
key <- subset(use,label=="adult_H2AK119ub" & geometry=="summit_1to1" & tss==1000L)
example <- population(key)
print(tapply(example$peak_width,example$cls,median))
promoter <- example$promoter_any==1L
without <- feature_odds(example,promoter,FALSE)
with_width <- feature_odds(example,promoter,TRUE)
print(with_width$beta)
print(head(with_width$scores))
print(c(unadjusted=exp(without$beta["down"]),adjusted=exp(with_width$beta["down"])))

# 2. The distal model uses only the Distal Intergenic label. Downstream
# intervals form part of the combined descriptive category in 94c06
# but remain in the comparison group for this regression.
measure <- function(fit,meta,outcome,adjust) {
  model <- paste0(outcome," ~ C(cls)",if (adjust) " + lw + I(lw**2)" else "")
  index <- c("up","down")
  coefficient <- fit$beta[index]
  std_error <- sqrt(diag(fit$covariance))[index]
  data.frame(label=meta$label,geometry=meta$geometry,tss=meta$tss,outcome,model,
      term=paste0("C(cls)[T.",index,"]"),logOR=coefficient,
      lo=coefficient-critical*std_error,hi=coefficient+critical*std_error,
      odds=exp(coefficient),se=std_error,rows=length(fit$y),clusters=length(fit$clusters),
      converged=fit$converged,row.names=NULL)
}
fits <- summaries <- groups <- list()
for (k in seq_len(nrow(use))) {
  meta <- use[k,]
  d <- population(meta)
  for (outcome in outcomes) for (adjust in c(FALSE,TRUE)) {
    y <- d[[outcome]]==1L
    fit <- feature_odds(d,y,adjust)
    id <- paste(meta$label,meta$geometry,meta$tss,outcome,as.integer(adjust),sep="/")
    fits[[id]] <- fit
    summaries[[id]] <- measure(fit,meta,outcome,adjust)
    groups[[id]] <- data.frame(id,chr=fit$clusters,n=tabulate(fit$chrom+1L),
        feature=tabulate(fit$chrom[y]+1L,nbins=length(fit$clusters)))
  }
}
reported <- do.call(rbind,summaries)
print(subset(reported,label=="adult_H2AK119ub" & tss==1000 & outcome=="promoter_any"))
saveRDS(fits,file.path(table_dir,"width_models.rds"))
write_precise(reported,file.path(table_dir,"width_adjusted.tsv"))
write_precise(do.call(rbind,groups),file.path(table_dir,"cluster_counts.tsv"))
cat("Saved",length(fits),"binomial fits and",nrow(reported),"class coefficients in",table_dir,"\n")
