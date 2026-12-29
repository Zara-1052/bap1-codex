# 25_assays/section_25k_repairing.R
# Does the apparent signal adjustment depend on which controls form a pair?
# Unit: a one-to-one assignment of animals within each collection date.
# Inputs: 25g library shares and territories and the 25d integer counts.
# Outputs: tables/reassignment/ all valid pairings, assignment summaries,
# H3K27me3 active-cell effects and same-label comparisons.
# Working directory: research/R
# Rscript 25_assays/section_25k_repairing.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
out <- file.path(assay_root,"reassignment")
dir.create(out,showWarnings=FALSE)
fraction <- readRDS(file.path(assay_root,"excess/shares_and_territory.rds"))
x <- fraction$x
t <- fraction$t
raw <- readRDS(file.path(assay_root,"all_counts.rds"))[assay_sample==TRUE & version=="full"]
comparison <- c("me3_only","bivalent","active","ov_up","ov_down","ov_up_readable",
                "ov_down_readable","hox","me3_only__down","me3_only__up","bivalent__down")
negative_control <- c("me3_only","active","bivalent","ov_up","ov_down","hox",
                      "me3_only__up","bivalent__down","quiet")
# Use the order in which the samples were collected in the archived
# comparisons, including the descending public replicate numbers for ub.
x[,registration:=raw$number[match(sample,raw$library)]]
x[assay=="H2AK119ub_adult_reference",registration:=-registration]
setorder(x,assay,date,genotype,registration)
fields <- names(t)
profile <- function(id) mean_profile(x[sample==id],fields)

# 25k.1  Start with the two possible April 2025 assignments ----
# Active ub-gain and uncalled fractions have the same denominator.
# Verify the contrast independently by taking the ratio of integer counts.
me3 <- x[assay=="H3K27me3_adult"]
pair_lists <- within_date_pairs(me3)
stopifnot(length(pair_lists)==2L)
positions <- raw[assay=="H3K27me3_adult"]
control_signal <- setNames(log2(positions$active__up/positions$active__none),positions$library)
alternate <- list()
for (i in 1:2) {
  matching <- pair_lists[[i]]
  c <- me3[match(matching$ctrl,sample)]
  m <- me3[match(matching$mut,sample)]
  a <- log2(m$active__up/c$active__up)
  b <- log2(m$active__none/c$active__none)
  effect <- control_signal[m$sample]-control_signal[c$sample]
  stopifnot(max(abs(a-b-effect))<1e-12)
  domain <- log2(m$me3_only/c$me3_only)
  alternate[[i]] <- data.table(pairing=c("original","alternative")[i],ctrl=c$sample,mut=m$sample,
             active_up=a,active_none=b,up_minus_none=a-b,me3_only=domain,
             me3_minus_quiet=domain-log2(m$quiet/c$quiet),direct=as.numeric(effect))
}
ac <- rbindlist(alternate)
print(ac)
write_precise(ac,file.path(out,"me3_active_pairings.tsv"))
ac_summary <- ac[,.(pairs=paste(sub(".*Ctrl","Ctrl",ctrl),sub(".*Mut","Mut",mut),sep=":",collapse=";"),
                   effects=paste(sprintf("%+.3f",direct),collapse=","),n_positive=sum(direct>0),
                   mean=mean(direct)),by=pairing]
write_precise(ac_summary,file.path(out,"me3_summary.tsv"))

# 25k.2  Enumerate all assignments for each mark and age ----
# Re-pairing preserves the mean raw log ratio in balanced data. Thresholding
# on enrichment can change which adjusted estimates survive, and pair signs
# can change regardless of the mean.
measure <- list()
for (assay_id in unique(x$assay)) {
  d <- x[assay==assay_id]
  cohorts <- if(assay_id=="RING1B_adult") c("all","primary") else "all"
  for (cohort_name in cohorts) {
    include <- if(cohort_name=="all") d else d[primary==TRUE]
    options <- within_date_pairs(include)
    for (i in seq_along(options)) {
      match <- options[[i]]
      members <- rbindlist(lapply(seq_len(nrow(match)),function(j) {
        ct <- match$ctrl[j]
        mu <- match$mut[j]
        z <- compare_fractions(profile(ct),profile(mu),t)
        cbind(ctrl_id=ct,mut_id=mu,z[quantity %in% comparison])
      }))
      original <- all(x$pair[match(match$ctrl,x$sample)]==x$pair[match(match$mut,x$sample)])
      label <- paste(match$ctrl,match$mut,sep="~",collapse=";")
      id <- paste(assay_id,cohort_name,i)
      measure[[id]] <- cbind(assay=assay_id,cohort=cohort_name,pairing=i-1L,
                original_pairing=original,pairs=label,members)
    }
  }
}
tests <- rbindlist(measure)
# Above the 1.5 threshold retain the adjustment only when both ratios
# are positive. Preserve the complete raw set and the printed values too.
estimates <- tests[,.(adj_mean=if(any(stable)) mean(adj[stable],na.rm=TRUE) else NA_real_,
              adj_n_neg=sum(adj[stable]<0,na.rm=TRUE),adj_n=sum(stable),
              adj_values=paste(ifelse(is.finite(adj),sprintf("%+.3f",adj),"+nan"),collapse=","),
              raw_mean=mean(raw),raw_n_neg=sum(raw<0L),n=.N),
           by=.(assay,cohort,pairing,original_pairing,pairs,quantity)]
stopifnot(all(estimates[,sum(original_pairing),by=.(assay,cohort,quantity)]$V1==1L))
range_safe <- function(x,f) if(any(is.finite(x))) f(x,na.rm=TRUE) else NA_real_
summary <- estimates[,.(n_pairings=.N,original_adj=adj_mean[original_pairing],
  original_neg=paste0(adj_n_neg[original_pairing],"/",adj_n[original_pairing]),
  adj_min=range_safe(adj_mean,min),adj_max=range_safe(adj_mean,max),
  neg_counts=paste(sort(unique(paste0(adj_n_neg,"/",adj_n))),collapse=","),
  original_raw=raw_mean[original_pairing],
  raw_neg_counts=paste(sort(unique(paste0(raw_n_neg,"/",n))),collapse=",")),
  by=.(assay,cohort,quantity)]
print(summary[assay=="RING1B_adult" & cohort=="primary"])
saveRDS(tests,file.path(out,"pair_members.rds"))
write_precise(estimates,file.path(out,"pairing_sensitivity.tsv"))
write_precise(summary,file.path(out,"pairing_sensitivity_summary.tsv"))

# 25k.3  Observations from the same genotype and date provide a negative control ----
# Preserve both directions since enrichment is assessed in the reference
# sample. In the historical sensitivity only, split RING1B mutants by
# the initial classification of detectable deletion. The low-depth calls
# are not reliable genotype assignments. Continue using the lab labels.
null <- list()
for (i in seq_len(nrow(x))) {
  peers <- which(x$assay==x$assay[i] & x$date==x$date[i] & x$sample!=x$sample[i])
  for (j in peers) {
    if (x$genotype[i]==x$genotype[j]) {
      label <- paste0("same label (",x$genotype[i],")")
    } else if (x$assay[i]=="RING1B_adult" && x$genotype[i]=="mut") {
      label <- if (x$sample[i] %in% c("Ring1Bmut1","Ring1Bmut2"))
        "undeleted mut vs ctrl" else "deleted mut vs ctrl"
    } else next
    vals <- compare_fractions(profile(x$sample[j]),profile(x$sample[i]),t)[quantity %in% negative_control]
    vals[stable==FALSE | quantity=="quiet",adj:=NA_real_]
    null[[paste(i,j)]] <- cbind(assay=x$assay[i],date=x$date[i],kind=label,
                                A=x$sample[i],B=x$sample[j],vals)
  }
}
all_null <- rbindlist(null)
wide <- dcast(all_null,assay+date+kind+A+B+R_quiet~quantity,value.var=c("raw","adj"),sep="::")
show <- c("R_quiet","raw::me3_only","raw::quiet","adj::ov_up","adj::ov_down","adj::hox",
          "adj::me3_only","adj::bivalent__down","adj::me3_only__up")
spread <- wide[,lapply(.SD,function(v)mean(abs(v),na.rm=TRUE)),by=.(assay,kind),.SDcols=show]
print(spread[assay=="RING1B_adult"])
write_precise(wide,file.path(out,"null_pairs.tsv"))
write_precise(spread,file.path(out,"null_pairs_abs_summary.tsv"))
cat("Saved assignments and same-label controls in",out,"\n")
