# 29_visibility/section_29v28_match_quiet_regions.R
# Can assay differences at RNA-poor windows be explained by unequal sequence visibility?
# Unit    a weighted ratio of profile means, with the same chromosome draws in each arm
# Inputs  29v27 sequence and assay measurements and 29sp10 previous quiet ratios
# Outputs 29_visibility/tables/ visibility_quiet_support, weights, ratios and unsupported fits
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v28_match_quiet_regions.R

library(data.table)
setDTthreads(1L)
source("29_visibility/visibility.R")
source("29_polycomb/overlap_weights.R")
source("29_polycomb/chromosome_draws.R")
out <- visibility_root
input <- readRDS(file.path(out,"reference_visibility.rds"))
d <- input$positions
tracks <- input$tracks
prior <- fread("29_specificity/tables/laas_all_ratios.tsv.gz")
choices <- list(both_high=list(d$both_upper_quartile,d$expressed_3),
   both_no_RNA=list(d$both_upper_quartile & d$silent,d$expressed_3),
   public_hilo=list(d$p21_high,d$p21_low),control_hilo=list(d$wt_high,d$wt_low))
adjustment <- list(raw=character(),visibility=visibility_fields,
                   sequence=c(visibility_fields,"gc","cgs","gc_sq","cgs_sq"))

# 29v28.1  Examine the 200 jointly high and 124 expressed intervals ----
# An additional 27 quiet windows have at least one aligned RNA
# record. They are removed only in the stricter second contrast.
print(d[both_upper_quartile | expressed_3,.(n=.N,mean_hidden=mean(fraction),
   clear_mates=mean(usable180),mean_gc=mean(gc)),by=.(expressed_3,silent)])

# 29v28.2  Match on physical visibility, then add the sequence covariates ----
# Rank changes and exposure classes remain fixed. The richer
# match can have a smaller effective size in either arm.
support <- failed <- estimates <- weights <- list()
for (test in names(choices)) {
  high <- choices[[test]][[1L]]
  low <- choices[[test]][[2L]]
  stopifnot(!any(high & low))
  use <- which(high | low)
  a <- d[use]
  selected <- high[use]
  draws <- chromosome_draws(a$chrom)
  for (policy in names(adjustment)) {
    key <- data.table(test,mode=policy,n_case=sum(selected),n_other=sum(!selected))
    terms <- adjustment[[policy]]
    z <- if (length(terms)) as.matrix(a[,..terms]) else matrix(0,nrow(a),0L)
    fit <- tryCatch(overlap_weights(selected,z),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      failed[[length(failed)+1L]] <- cbind(key,reason=conditionMessage(fit))
      next
    }
    w <- cbind(fit$high,fit$low)
    denominator <- chromosome_totals(w,a$chrom,draws)
    stopifnot(min(denominator)>0)
    weights[[length(weights)+1L]] <- cbind(a[,.(landmark,part,chrom,start,end)],key,high=w[,1],low=w[,2])
    info <- cbind(key,ess_case=1/sum(w[,1]^2),ess_other=1/sum(w[,2]^2))
    for (feature in c("fraction","usable180","gc"))
      info[,(paste(feature,c("case","other"),sep="_")):=as.list(as.vector(crossprod(w,a[[feature]])))]
    info[,max_smd:=max(c(0,abs(fit$balance$weighted_smd)))]
    support[[length(support)+1L]] <- info

    # 29v28.3  Estimate each library ratio before averaging ----
    # Public profiles already combine the contributing libraries.
    # For a single score there is no between-library interval.
    for (id in names(tracks)) {
      identity <- strsplit(id,"_",fixed=TRUE)[[1L]]
      y <- tracks[[id]][use,,drop=FALSE]
      mass <- crossprod(w,y)
      ratio <- mass[1L,]/mass[2L,]
      half <- if (length(ratio)>1) qt(.975,length(ratio)-1L)*sd(ratio)/sqrt(length(ratio)) else NA_real_
      above <- chromosome_totals(y*w[,1L],a$chrom,draws)/denominator[,1L]
      below <- chromosome_totals(y*w[,2L],a$chrom,draws)/denominator[,2L]
      stopifnot(min(above,below,mass)>0)
      limits <- quantile(rowMeans(above/below),c(.025,.975))
      estimates[[length(estimates)+1L]] <- cbind(key,group=identity[1L],mark=identity[2L],platform=identity[3L],
         n=ncol(y),numerator=mean(mass[1L,]),reference=mean(mass[2L,]),ratio=mean(ratio),
         low=mean(ratio)-half,high=mean(ratio)+half,chr_low=limits[1L],chr_high=limits[2L])
    }
  }
}
model <- rbindlist(support)
results <- rbindlist(estimates)
rejected <- rbindlist(failed)
if (!ncol(rejected)) rejected <- data.table(test=character(),mode=character(),n_case=integer(),
                                          n_other=integer(),reason=character())
initial <- results[test=="both_high" & mode=="raw" & mark!="H3K27me3"]
earlier <- prior[group=="both_upper_quartile"][initial,on=c(cohort="group",mark="mark",assay="platform")]
stopifnot(max(abs(earlier$ratio-initial$ratio))<3e-6)
print(results[mark=="H3K36me3" & mode=="sequence" & group %in% c("ctrl","P21") & platform!="input",
       .(test,group,platform,ratio,chr_low,chr_high)])
write_precise(model,file.path(out,"visibility_quiet_support.tsv"))
write_precise(results,file.path(out,"visibility_quiet_ratios.tsv"))
write_precise(rbindlist(weights),file.path(out,"visibility_quiet_weights.tsv.gz"))
write_precise(rejected,file.path(out,"visibility_quiet_unsupported.tsv"))
cat("Saved",nrow(results),"matched profile comparisons and",nrow(rejected),"failed models in",out,"\n")
