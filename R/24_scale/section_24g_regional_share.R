# 24_scale/section_24g_regional_share.R
# Does the plotting offset explain the apparent loss over genes and peaks?
# Unit: a distinct region, then a library's total across those regions.
# Inputs: 24c2 library depths, 24d regions, 24e3 bin sums, 24e4 native
# run sums and 24f factors, coverage and date offsets.
# Outputs: tables/regions/ matrices, exclusions, ratios, date contrasts,
# paired consequences of changing the denominator and residual offsets.
# Working directory: research/R
# Rscript 24_scale/section_24g_regional_share.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
trace <- "24_scale/tables/trace"
out <- "24_scale/tables/regions"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
raw <- readRDS(file.path(trace,"region_sums.rds"))
native <- readRDS(file.path(trace,"native_ub.rds"))$quiet
libraries <- fread(file.path(trace,"version_hashes.tsv"),colClasses=list(character="date"))
libs <- libraries$lib
control <- libraries$genotype=="ctrl"
dates <- unique(libraries$date)
depth <- fread(file.path(trace,"library_stats.tsv"))[match(libraries$srr,srr)]
coverage <- fread(file.path(trace,"coverage_per_fragment.tsv"))
offsets <- fread(file.path(trace,"offset_summary.tsv"))
stopifnot(identical(libs,colnames(native)),identical(libraries$srr,depth$srr),
          all(table(libraries$date,control)[,1]==table(libraries$date,control)[,2]))

# 24g.1  Why a fragment count and a coverage denominator differ ----
# Here is one gene region under each denominator. A fragment's contribution
# to bin coverage grows with its length. For a library share, one million
# units refer to all readable covered bins. The archived "depth" comparison
# used one million *fragments* even when the numerator counted covered bins.
all_cov <- coverage[type=="frag_all"][match(libs,lib)]
q_cov <- coverage[type=="frag_q30u"][match(libs,lib)]
denominators <- data.table(lib=libs,
  share_all=all_cov$readable_cov,share_q30u=q_cov$readable_cov,
  depth_all=depth$n_all,depth_q30u=depth$n_unique,
  midpoint_readable=depth$n_readable_mid,midpoint_unique=depth$n_unique)
stopifnot(identical(q_cov$n_frag,depth$n_unique),identical(all_cov$n_frag,depth$n_all))
gene <- raw$frag_q30u$pcgenes[1]
print(gene)
example <- denominators[,.(lib,share_q30u,depth_q30u)]
example[,covered:=unlist(gene[,..libs],use.names=FALSE)]
example[,share_per_million:=covered/(share_q30u/1e6)]
example[,historical_per_million:=covered/(depth_q30u/1e6)]
print(example)
write_precise(denominators,file.path(out,"denominators.tsv"))

# The original quiet tiles alone used the native BigWig sum, which rounds
# each height × width to float32. Keep the whole-bin result alongside it.
whole <- as.matrix(raw$rnorm$quietwin[,..libs])
quiet_rounding <- data.table(lib=libs,n=nrow(whole),different=colSums(whole!=native),
    max_abs=apply(abs(whole-native),2,max),mean_abs=colMeans(abs(whole-native)))
print(quiet_rounding)
write_precise(quiet_rounding,file.path(out,"quiet_rounding.tsv"))

# 24g.2  Preserve exact duplicates and the excluded zero means ----
# Whole-bin windows start at floor(start/50) and end before ceil(end/50).
# The UCSC set contains repeated coordinates. Keep only the first of an
# exact repetition. Partly overlapping records still contribute separately.
sets <- names(raw$frag_all)
matrix_source <- c(share_all="frag_all",share_q30u="frag_q30u",rnorm="rnorm",
                   midpoint_readable="midpoint",midpoint_unique="midpoint",
                   depth_all="frag_all",depth_q30u="frag_q30u")
matrices <- eligibility <- list()
region_summary <- per_date <- list()
for (s in sets) {
  rows <- raw$frag_all[[s]][,.(chrom,start,end)]
  keep <- !duplicated(rows)
  print(rows[!keep])
  eligible <- cbind(rows,first_coordinate=keep)
  stats <- list()
  for (name in names(matrix_source)) {
    data <- raw[[matrix_source[name]]][[s]]
    stopifnot(identical(rows,data[,.(chrom,start,end)]))
    values <- as.matrix(data[keep,..libs])
    if (name=="rnorm" && s=="quietwin") values <- native[keep,,drop=FALSE]
    if (name!="rnorm") values <- sweep(values,2,denominators[[name]]/1e6,"/")
    # Keep the unfiltered measurement matrix. A zero in either genotype
    # excludes the log ratio but can still contribute to summed signal.
    matrices[[s]][[name]] <- cbind(rows[keep],as.data.table(values))
    ctrl <- rowMeans(values[,control,drop=FALSE])
    mut <- rowMeans(values[,!control,drop=FALSE])
    both <- ctrl>0 & mut>0
    effect <- rep(NA_real_,length(ctrl))
    effect[both] <- log2(mut[both]/ctrl[both])
    stats[[name]] <- data.table(index=which(keep),control=ctrl,mutant=mut,
                                both_positive=both,log2FC=effect)
    # Weight six preparations equally for the pooled estimate. Within
    # each date instead average log totals, then give every date one vote.
    sums <- colSums(values)
    pooled <- log2(mean(sums[!control])/mean(sums[control]))
    paired <- vapply(dates,function(date) {
      here <- libraries$date==date
      mean(log2(sums[here & !control]))-mean(log2(sums[here & control]))
    },0)
    id <- paste(s,name)
    per_date[[id]] <- data.table(set=s,scale=name,date=dates,effect=as.numeric(paired))
    region_summary[[id]] <- data.table(set=s,scale=name,n_regions=nrow(values),n_tested=sum(both),
         median_lfc=median(effect[both]),mean_lfc=mean(effect[both]),frac_negative=mean(effect[both]<0),
         ratio_of_sums_6v6=pooled,ratio_of_sums_mean_over_dates=mean(paired),
         ratio_of_sums_per_date=paste(sprintf("%.3f",paired),collapse=";"))
  }
  eligibility[[s]] <- list(coords=eligible,stats=stats)
}
measured <- rbindlist(region_summary)
dates_table <- rbindlist(per_date)
print(measured[set=="pcgenes",.(scale,n_tested,median_lfc,frac_negative,ratio_of_sums_mean_over_dates)])
saveRDS(matrices,file.path(out,"matrices.rds"))
saveRDS(eligibility,file.path(out,"observations.rds"))
write_precise(measured,file.path(out,"region_stats.tsv"))
write_precise(dates_table,file.path(out,"by_date.tsv"))

# 24g.3  How much of the scale difference remains after the correction? ----
# Compare plotted and coverage-based ratios after subtracting the measured
# offset. The first audit used contrasts printed to three decimals. Preserve
# that calculation separately to reveal exactly what rounding changes.
date_values <- dcast(dates_table,set+date~scale,value.var="effect")
date_values[,offset:=offsets$lab_offset_log2_total_rnorm[match(date,offsets$date)]]
residuals <- audit <- consequences <- list()
for (frag in c("all","q30u")) {
  z <- date_values[,.(set,date,ros_rnorm=rnorm,ros_share=get(paste0("share_",frag)),
                     ros_perfrag=get(paste0("depth_",frag)),offset)]
  z[,resid_share:=ros_rnorm-ros_share-offset]
  z[,resid_perfrag:=ros_rnorm-ros_perfrag-offset]
  z[,c("correction","changed_sign"):=list(ros_share-ros_perfrag,sign(ros_share)!=sign(ros_perfrag))]
  residuals[[frag]] <- z
  fmt <- function(x) paste(sprintf("%+.3f",x),collapse=";")
  audit[[frag]] <- z[order(date),{
    earlier <- round(ros_rnorm,3)-round(ros_perfrag,3)-offset
    current <- round(ros_rnorm,3)-round(ros_share,3)-offset
    list(resid_original=fmt(earlier),resid_corrected=fmt(current),
         max_abs_original=max(abs(earlier)),max_abs_corrected=max(abs(current)))
  },by=set]
  for (s in sets) {
    old <- eligibility[[s]]$stats[[paste0("depth_",frag)]]
    new <- eligibility[[s]]$stats[[paste0("share_",frag)]]
    stopifnot(identical(old$both_positive,new$both_positive))
    change <- new$log2FC-old$log2FC
    consequences[[paste(s,frag)]] <- data.table(set=s,frag,n=sum(!is.na(change)),
      changed_direction=sum(sign(new$log2FC)!=sign(old$log2FC),na.rm=TRUE),
      median_change=median(change,na.rm=TRUE),max_abs=max(abs(change),na.rm=TRUE))
  }
}
closure <- rbindlist(residuals,idcol="frag")
print(closure[changed_sign==TRUE])
print(closure[,.(previous=max(abs(resid_perfrag)),current=max(abs(resid_share))),by=frag])
write_precise(closure,file.path(out,"offset_residuals.tsv"))
write_precise(rbindlist(audit,idcol="frag"),file.path(out,"rounded_residuals.tsv"))
write_precise(rbindlist(consequences),file.path(out,"gene_peak_changes.tsv"))
cat("Saved region data and effects under each denominator in",out,"\n")
