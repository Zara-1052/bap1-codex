# 66_noncg/section_66l4_GST_prevalence.R
# How often do shared CAC sites increase in a tested GST peak?
# Unit  one tested GST peak outside Cre in one coverage or CG stratum
# Inputs  66l2 sums, 66g2 peak annotations, 66q6 merged tracks
# Outputs  66_noncg/tables/{GST401_inputs.rds,combined_prevalence.tsv,
#          combined_cohorts.rds,combined_wide.tsv.gz}
# Working directory  research/R. Rscript 66_noncg/section_66l4_GST_prevalence.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/feature_tables.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
contexts <- c("CAC","CA","CC","CTC","CAother")
labels <- c("row","Fold","group","nref_200","signal_ok","core_cre","core_artifact",
             "n_CAC","n_CTC","n_CC","n_CA","n_CAother","adult_mCG_diff","adult_hCG_diff",
             "ncg","cg_coverage","overlap_K119ub","overlap_K119ub_up","overlap_K119ub_down")
meta <- read_features("GST401",labels)
profiles <- readRDS(file.path(out,"legacy_signals.rds"))
all <- readRDS(file.path(out,"combined_intervals.rds"))[feature == "GST401"]
keys <- c("chr","start","end")

# 66l4.1  Keep the assay row and full genomic interval as distinct keys
# The original width assertion failed before any prevalence calculation.
# Use each measured width and separately flag true 401 bp windows.
stopifnot(!anyDuplicated(meta$row),!anyDuplicated(profiles,by = keys),!anyDuplicated(all$row))
measured <- profiles[meta[all,on = "row"],on = keys]
measured[, width := end-start]
stopifnot(all(measured$row == all$row),!anyNA(measured$Fold),!anyNA(measured$prior_Fold),
          max(abs(measured$Fold-measured$prior_Fold)) < 1e-6,min(measured$width) >= 401L)
wide <- measured[width != 401L]
print(wide[,.N,by = .(group,core_cre)])
write_precise(wide[,.(chr,start,end,row,Fold,group,core_cre,nref_200,width)],file.path(out,"combined_wide.tsv.gz"))
d <- measured[core_cre == FALSE]
d[, chrom := as.integer(sub("^chr","",chr))]
d[, fold5 := (chrom-1L) %% 5L]

# 66l4.2  The rate and the density have different denominators
# Missing observations leave the percentage undefined. The density is
# the modeled excess count of modified positions per kilobase.
for (context in contexts) {
    value <- function(field) d[[paste(context,field,sep = "_")]]
    support <- value("n")
    stopifnot(all(support <= d[[paste0("n_",context)]]))
    delta <- value("mut")-value("ctrl")
    available <- ifelse(support > 0L,support,NA_real_)
    fields <- paste(context,c("delta","mid","dose"),sep = "_")
    d[, (fields) := .(100*delta/available,50*(value("mut")+value("ctrl"))/available,delta*1000/width)]
}
saveRDS(d,file.path(out,"GST401_inputs.rds"))
sets <- with(d,list(noncre = rep(TRUE,nrow(d)),
    dense = CAC_n >= 10L & CAC_n >= .9*n_CAC & CA_n >= .9*n_CA,
    exact401 = width == 401L,noCG = nref_200 == 0L & width == 401L,
    sec56_nonincrease = cg_mc_log2fc <= 0,sec56_increase = cg_mc_log2fc > 0,
    no_ub = overlap_K119ub == 0L,lower_mCG = ncg >= 2L & cg_coverage >= .75 & adult_mCG_diff < 0,
    higher_mCG = ncg >= 2L & cg_coverage >= .75 & adult_mCG_diff > 0))
cohorts <- lapply(sets,which)
saveRDS(list(keys = d[,.(chr,start,end,row)],included = cohorts),file.path(out,"combined_cohorts.rds"))
print(vapply(cohorts,length,1L))

# 66l4.3  Classify an observed difference at five thresholds in points
# Keep ties in the middle category. A missing pair has no direction.
# Recompute fractions and means after omitting each chromosome in turn.
prevalence <- function(x,context) {
    delta <- x[[paste0(context,"_delta")]]
    present <- which(is.finite(delta))
    y <- delta[present]
    n <- x[[paste0(context,"_n")]][present]
    chrom <- x$chrom[present]
    count <- tabulate(chrom,19L)
    drop <- length(y) - count
    stopifnot(all(drop > 0L))
    sum_by_chr <- function(v) {
        z <- rowsum(v,chrom)
        all <- numeric(19L)
        all[as.integer(rownames(z))] <- z[,1]
        all
    }
    jack_se <- function(z) sqrt(18*mean((z-mean(z))^2))
    average <- mean(y)
    se <- jack_se((sum(y)-sum_by_chr(y))/drop)
    rbindlist(lapply(c(0,.5,2,5,10),function(t) {
        up <- y > t + 1e-6
        down <- y < -t - 1e-6
        omit <- (sum(up)-sum_by_chr(as.integer(up)))/drop
        data.table(context,n_input = nrow(x),n_with_sites = length(y),n_sites = sum(n),mean_sites_per_peak = mean(n),
            n_chrom = sum(count>0L),threshold_pp = t,n_increase = sum(up),n_decrease = sum(down),
            n_within = sum(!(up|down)),fraction_increase = mean(up),jack_se_fraction_increase = jack_se(omit),
            mean_locus = average,mean_site = weighted.mean(y,n),median = median(y),jack_se_mean = se,
            jack_lo = average-1.96*se,jack_hi = average+1.96*se)
    }))
}
summaries <- list()
for (subset in names(cohorts)) for (direction in unique(d$group)) {
    rows <- cohorts[[subset]]
    data <- d[rows[d$group[rows] == direction]]
    stats <- rbindlist(lapply(contexts,function(context) prevalence(data,context)))
    summaries[[paste(subset,direction)]] <- cbind(data.table(subset,group = direction),stats)
}
results <- rbindlist(summaries)
print(results[subset == "noncre" & context == "CAC" & threshold_pp == 0])
write_precise(results,file.path(out,"combined_prevalence.tsv"))
cat("Saved the",nrow(d),"GST rows and",nrow(results),"prevalence comparisons in",out,"\n")
