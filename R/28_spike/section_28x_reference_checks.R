# 28_spike/section_28x_reference_checks.R
# Does the calibration signal follow collection date or sequencing
# depth? Can transgene-aligning reads alone resolve a control's label?
# Unit: one reaction, a genotype group on one date or a flagged 10 kb bin.
# Inputs: 28r scores, 28s genotype test, 28v ratios, 20a public metadata
# and 22e shares on the same adult H2AK119ub libraries.
# Outputs: tables/checks/ rank inputs, date tests, control phenotypes,
# exclusion effects and the influence of the one flagged bin.
# Working directory: research/R
# Rscript 28_spike/section_28x_reference_checks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_spike/calibrated_ratios.R")
base <- "28_spike/tables"
folder <- file.path(base,"competitive/connected")
out <- file.path(base,"checks")
dir.create(out,showWarnings=FALSE)
read <- function(p) fread(p,na.strings=c("","NA"),colClasses=list(character="collection_date"))
public <- read("20_fragments/tables/public_metadata.tsv")
expanded <- read(file.path(base,"expansion/per_library_log2.tsv"))
pilot <- read(file.path(folder,"pilot/library_summary.tsv"))[mark %in% c("H3K27ac","H3K27me3")]
pilot[public,on=c(library="public_name"),spots:=i.spots]
pilot[,total_mouse_depth_est:=spots*mouse_concordant_rate]
fields <- c("library","mark","genotype","collection_date","mouse_pairs_est","ecoli_pairs_masked","total_mouse_depth_est")
all <- rbind(expanded[,..fields],pilot[,..fields])
stopifnot(nrow(all)==24L,!anyDuplicated(all$library),!anyNA(all))

# 28x.1  Compare ranks before and after removing date means ----
# This whole-library depth estimate assumes the observed head's mouse
# concordance rate generalizes. Use log depth and log fraction, then
# center each separately within a collection date before ranking.
all[,log_fraction:=log2(ecoli_pairs_masked/mouse_pairs_est)]
all[,log_depth:=log10(total_mouse_depth_est)]
all[,day:=as.integer(as.Date(collection_date))]
panels <- list("ub+me1 (20)"=all[mark %in% c("H2AK119ub","H3K27me1")],
               "all 24"=all,"ub (12)"=all[mark=="H2AK119ub"],"me1 (8)"=all[mark=="H3K27me1"])
rank_test <- function(x,y) {
  rho <- cor(rank(x,ties.method="average"),rank(y,ties.method="average"))
  df <- length(x)-2L
  statistic <- rho*sqrt(df/(1-rho^2))
  list(rho=rho,p=2*pt(-abs(statistic),df))
}
inputs <- comparison <- centered <- fractions <- list()
for (label in names(panels)) {
  d <- copy(panels[[label]])
  lf <- d$log_fraction
  depth <- rank_test(d$log_depth,lf)
  time <- rank_test(d$day,lf)
  d[,c("depth_resid","fraction_resid","date_n"):=list(log_depth-mean(log_depth),
                                                   log_fraction-mean(log_fraction),.N),by=collection_date]
  within <- rank_test(d$depth_resid,d$fraction_resid)
  d[,c("fraction_rank","depth_rank","date_rank"):=list(rank(log_fraction),rank(log_depth),rank(day))]
  d[,c("centered_fraction_rank","centered_depth_rank"):=list(rank(fraction_resid),rank(depth_resid))]
  inputs[[label]] <- cbind(set=label,d)
  # The original F test kept dates with more than one reaction, while
  # eta squared included every date. All these dates meet both rules.
  groups <- d[,.(n=.N,center=mean(log_fraction),low=min(2^log_fraction),high=max(2^log_fraction)),by=collection_date]
  eta <- sum(groups$n*(groups$center-mean(lf))^2)/sum((lf-mean(lf))^2)
  fit <- lm(log_fraction~factor(collection_date),data=d[date_n>1L])
  comparison[[label]] <- data.table(set=label,n=nrow(d),spearman_depth_rho=depth$rho,spearman_depth_p=depth$p,
              spearman_date_rho=time$rho,spearman_date_p=time$p,n_dates=nrow(groups),date_eta2=eta,
              anova_date_p=anova(fit)[["Pr(>F)"]][1L])
  centered[[label]] <- data.table(set=label,within_date_spearman_rho=within$rho,p=within$p)
  fractions[[label]] <- cbind(set=label,groups)
}
print(rbindlist(comparison))
print(rbindlist(centered))
print(expanded[,.(minimum=min(ecoli_fraction_of_mouse),maximum=max(ecoli_fraction_of_mouse),
           max_over_min=max(ecoli_fraction_of_mouse)/min(ecoli_fraction_of_mouse))])
write_precise(rbindlist(inputs),file.path(out,"ranked_libraries.tsv"))
write_precise(rbindlist(comparison),file.path(out,"fraction_correlations.tsv"))
write_precise(rbindlist(centered)[set!="all 24"],file.path(out,"fraction_depth_within_date.tsv"))
write_precise(rbindlist(fractions),file.path(out,"date_fractions.tsv"))

# 28x.2  Compare Ctrl3 with both genotype groups on the labelling assays ----
# Keep the older and readable-only summaries separate. Gain/loss sites
# were selected using these same libraries, so these ranges describe a
# pattern in the data and cannot independently establish genotype.
primary <- fread(file.path(folder,"expansion/species_counts_primary.tsv"))
vector <- fread(file.path(folder,"expansion/puc19_junction_reads.tsv"))
labels <- expanded[,.(library,collection_date,mark,genotype)]
labels[primary[species=="P1_cre"],on="library",cre_pairs:=i.pairs]
labels[is.na(cre_pairs),cre_pairs:=0L]
labels <- merge(labels,vector,by="library",all.x=TRUE)
versions <- list(historical="22_ubiquitin/tables/historical/library_shares.tsv",
                 readable="22_ubiquitin/tables/library_shares.tsv")
comparisons <- list()
for (name in names(versions)) {
  shares <- fread(versions[[name]],colClasses=list(character="date"))[mark=="H2AK119ubLate",
       .(public_name,date,genotype,s_active,s_ov_up,s_ov_down,s_quiet)]
  stopifnot(setequal(shares$public_name,labels[mark=="H2AK119ub",library]))
  write_precise(shares,file.path(out,paste0("ctrl3_",name,".tsv")))
  annotated <- merge(labels[mark=="H2AK119ub"],shares,
       by.x=c("library","collection_date","genotype"),by.y=c("public_name","date","genotype"))
  stopifnot(nrow(annotated)==12L)
  comparisons[[name]] <- cbind(basis=name,annotated)
}
reaction_shares <- rbindlist(comparisons)
ranges <- reaction_shares[,.(cre_min=min(cre_pairs),cre_max=max(cre_pairs),up_min=min(s_ov_up),up_max=max(s_ov_up),
              down_min=min(s_ov_down),down_max=max(s_ov_down)),by=.(basis,genotype)]
print(reaction_shares[library=="H2AK119ubLateCtrl3"])
print(ranges)
write_precise(labels,file.path(out,"transgene_hits.tsv"))
write_precise(reaction_shares,file.path(out,"control_shares.tsv"))
write_precise(ranges,file.path(out,"control_ranges.tsv"))

# 28x.3  Remove the flagged interval from the raw-pair estimate ----
# Genotype screening used distinct positions. The ratio instead uses
# all accepted, unmasked pairs, including repeated endpoints. Check the
# impact of excluding that same 10 kb fragment-midpoint bin at both levels.
bins <- fread(file.path(base,"coverage/expansion/ecoli_genotype_bins.tsv"))
flagged <- bins[q<.05,bin]
print(bins[q<.05])
impact <- list()
for (lib in expanded$library) {
  d <- readRDS(file.path(folder,"scores",paste0(lib,".rds")))
  eligible <- d[primary_ecoli==TRUE]
  eligible[,bin:=((start+end)%/%2L)%/%10000L]
  excluded <- eligible[bin %in% flagged]
  raw <- nrow(eligible)
  distinct <- uniqueN(eligible,by=c("start","end"))
  impact[[lib]] <- data.table(library=lib,raw,distinct,raw_excluded=nrow(excluded),
               distinct_excluded=uniqueN(excluded,by=c("start","end")),
               change=log2(raw/(raw-nrow(excluded))))
}
affected <- rbindlist(impact)
print(affected[library=="H2AK119ubLateCtrl1"])
write_precise(affected,file.path(out,"flagged_bin.tsv"))
expanded[affected,on="library",shift:=i.change]
scenarios <- list(all_libraries=rep(TRUE,nrow(expanded)),
     control1_only=expanded$library=="H2AK119ubLateCtrl1")
contrasts <- list()
for (name in names(scenarios)) {
  test <- copy(expanded)
  test[which(scenarios[[name]]),log2_mouse_over_ecoli:=log2_mouse_over_ecoli+shift]
  prior <- date_differences(expanded)
  after <- date_differences(test)
  stopifnot(identical(prior$collection_date,after$collection_date))
  contrasts[[name]] <- data.table(scope=name,mark=prior$mark,date=prior$collection_date,
      historical=prior$diff_log2_mut_minus_ctrl,updated=after$diff_log2_mut_minus_ctrl)
}
effects <- rbindlist(contrasts)
effects[,delta:=updated-historical]
print(effects[date=="2023-09-27"])
write_precise(effects,file.path(out,"flagged_bin_effects.tsv"))
cat("Saved controls, depth and calendar tests in",out,"\n")
