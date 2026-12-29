# 65_histones/06_development/section_65z2_matched_profiles.R
# Is the relative adult difference still apparent after balancing
# developmental ubiquitin level, width and control chromatin context?
# Unit    One adult library profile, then one date or matched library pair.
# Inputs  65y3 integer counts, 65y sample identities and 65z weights.
# Outputs 65_histones/06_development/tables/{samples,signal,date_means}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65z2_matched_profiles.R

source("65_histones/06_development/fixed_contrasts.R")
source("shared/precision.R")
out <- "65_histones/06_development/tables"
counts <- read.delim(file.path(out,"counts.tsv.gz"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
plan <- readRDS(file.path(out,"weight_sets.rds"))
data.table::setDTthreads(1L)

# 1. Begin with the full regions and all matched adult pairs.
# The CPM denominator includes all retained autosomal fragments.
# Unlike the edgeR tests this descriptive comparison has no >=24 filter.
cohort <- function(region,series) {
  d <- counts[counts$region==region,]
  samples <- sample_order(libraries,series)
  stopifnot(identical(d$dev_id,plan$ids[[region]]))
  ctrl <- samples$condition=="control"
  day <- samples$collection_date[ctrl]
  cpm <- relative_counts(d,samples)
  log <- log2(cpm+.25)
  list(cpm=cpm,log=log,meta=samples,control=ctrl,date=day,delta=log[,!ctrl]-log[,ctrl])
}
six <- cohort("full","lab_six")
row <- with(plan$scenarios,which(region=="full" & series=="lab_six" & scope=="all" &
                                 contrast=="dn" & standardize=="joint"))
w <- plan$weights[[row]]
print(six$meta[c("sample","condition","pair","collection_date")])
print(crossprod(w,six$delta))
cat("Mean paired contrast after joint balancing",mean(crossprod(w[,1]-w[,2],six$delta)),"\n")

# 2. Assign each pair equal weight or first average by collection.
# The interval uses the collection mean, sample SD across days and
# a t distribution with three or two degrees of freedom.
summarize <- function(change,dates,arm) {
  daily <- tapply(change,dates,mean)
  n <- length(daily)
  half <- qt(.975,n-1L)*sd(daily)/sqrt(n)
  data.frame(arm,n_pairs=length(change),n_dates=n,effect=mean(change),
          pair_min=min(change),pair_max=max(change),date_min=min(daily),date_max=max(daily),
          date_mean=mean(daily),date_lo=mean(daily)-half,date_hi=mean(daily)+half)
}
# The first summary averages log-transformed values. The second takes
# the log of the mean CPM, without a pseudocount. Both operate at fixed
# locations. Their signs need not agree.
profile <- function(assay,w,spec,metric) {
  value <- if (metric=="mean_logCPM") crossprod(w,assay$log) else log2(crossprod(w,assay$cpm))
  stopifnot(all(is.finite(value)))
  value <- rbind(value,difference=value[1,]-value[2,])
  ctrl <- assay$control
  delta <- value[,!ctrl]-value[,ctrl]
  if (metric=="mean_logCPM") {
    difference <- crossprod(w[,1]-w[,2],assay$delta)
    stopifnot(max(abs(delta["difference",]-difference))<1e-10)
  }
  labels <- assay$meta[c("sample","condition","pair","collection_date")]
  names(labels)[4] <- "date"
  rows <- data.frame(spec[rep(1L,nrow(labels)),],metric,labels,t(value),row.names=NULL)
  effects <- do.call(rbind,lapply(rownames(value),function(arm)
      summarize(delta[arm,],assay$date,arm)))
  dates <- do.call(rbind,lapply(rownames(value),function(arm) {
    daily <- tapply(delta[arm,],assay$date,mean)
    data.frame(arm,date=names(daily),effect=as.numeric(daily))
  }))
  list(samples=rows,effects=data.frame(spec[rep(1L,3L),],metric,effects,row.names=NULL),
       dates=data.frame(spec[rep(1L,nrow(dates)),],metric,dates,row.names=NULL))
}

# 3. Reuse each matrix for its unweighted and matched comparisons.
# The three-pair columns compare the same libraries across references.
results <- list()
for (region in c("full","summit")) for (series in c("lab_six","lab_three","full_three")) {
  data <- cohort(region,series)
  ids <- which(plan$scenarios$region==region & plan$scenarios$series==series)
  for (i in ids) {
    spec <- plan$scenarios[i,]
    weight <- plan$weights[[i]]
    results[[paste(i,"mean")]] <- profile(data,weight,spec,"mean_logCPM")
    results[[paste(i,"pooled")]] <- profile(data,weight,spec,"log_mean_CPM")
  }
}
samples <- do.call(rbind,lapply(results,"[[","samples"))
effects <- do.call(rbind,lapply(results,"[[","effects"))
dates <- do.call(rbind,lapply(results,"[[","dates"))
print(subset(effects,region=="full" & series=="lab_six" & scope=="all" & contrast=="dn" &
             metric=="mean_logCPM" & arm=="difference",c(standardize,effect,date_mean,date_lo,date_hi)))
write_precise(samples,file.path(out,"samples.tsv"))
write_precise(effects,file.path(out,"signal.tsv"))
write_precise(dates,file.path(out,"date_means.tsv"))
cat("Saved",nrow(samples),"sample summaries and",nrow(effects),"contrasts in",out,"\n")
