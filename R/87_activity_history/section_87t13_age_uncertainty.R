# 87_activity_history/section_87t13_age_uncertainty.R
# Does a small-sample model support a different loss fraction in adults?
# Unit: a log2 separation per library and a change in fraction across ages.
# Inputs: 87t04 counts and dates, 87t05 BigWig ratios, 87t07 and 87t10 contrasts.
# Outputs: tables/kappa.tsv, kappa_loo.tsv, frank_library_values.tsv,
#          frank_effects.tsv, flank_effects.tsv, history_effects.tsv and margins.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t13_age_uncertainty.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/age_effects.R")
source("87_activity_history/loss_inference.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
signals <- read.delim(file.path(history_tables,"library_values.tsv"))
tracks <- read.delim(file.path(history_tables,"track_ratios.tsv"))
bg <- read.delim(file.path(history_tables,"background_library_values.tsv"))
stopifnot(identical(samples$sample,bg$sample),identical(samples$sample,tracks$sample))

# 1. Assemble the within-library responses by key. Include an
# age-by-genotype contrast under pooled residual variance as well
# as the separate age fits of 87t07.
response <- function(name,method) {
  z <- signals %>% filter(filter=="unique",analysis==name,estimator==method)
  stopifnot(identical(z$sample,samples$sample))
  z$value
}
frank <- data.frame(frag_RoM=response("frank_late_early","RoM"),
             frag_MoL_p1=response("frank_late_early","MoL_p1"),
             track_RoM_zero=tracks$RoM_zero,track_RoM_covered=tracks$RoM_covered)
flank <- data.frame(far_flank_RoM=bg$RoM_far_flank,local_enrichment=bg$RoM_local_enrichment)
compare_fits <- function(name,y) {
  base <- age_effects(y,samples)
  base$adjust[base$adjust=="unadjusted"] <- "welch"
  pooled <- data.frame(adjust="joint_pooled",term="interaction",pooled_interaction(y,samples))
  both <- rbind(base,pooled)
  both$term[both$term=="interaction"] <- "adult_minus_P12"
  both %>% mutate(contrast=paste(name,adjust,term,sep="|")) %>% select(contrast,delta,se,df,lo,hi)
}
fitted <- bind_rows(lapply(names(frank),function(k) compare_fits(k,frank[[k]])))
neighbors <- bind_rows(lapply(names(flank),function(k) compare_fits(k,flank[[k]])))
margins <- bind_rows(lapply(names(frank),function(k)
   age_effects(frank[[k]],samples,TRUE) %>% filter(adjust=="collection",term!="interaction") %>%
      transmute(series=k,term,min_mut_minus_max_ctrl,max_mut_minus_min_ctrl)))
print(margins)
write_precise(margins,file.path(history_tables,"margins.tsv"))
write_precise(cbind(samples[c("sample","stage","gt")],frank[,1:3]),file.path(history_tables,"frank_library_values.tsv"))
write_precise(fitted,file.path(history_tables,"frank_effects.tsv"))
write_precise(neighbors,file.path(history_tables,"flank_effects.tsv"))

# 2. The external histories also allow separate tests of each
# component. An age effect in one arm can disappear when the mean
# of logs replaces the log of means.
comparisons <- list()
for (est in c("RoM","MoL_p1")) for (arm in c("Frank","Zhao","direct")) {
  suffix <- if (arm=="direct") "Frank_minus_Zhao" else arm
  y <- response(paste0("history_all_measured_",suffix),est)
  comparisons[[length(comparisons)+1L]] <- data.frame(est,arm,compare_fits(paste0("history_",arm),y))
}
contrasts <- bind_rows(comparisons)
print(filter(contrasts,grepl("collection.*adult_minus",contrast)))
write_precise(contrasts,file.path(history_tables,"history_effects.tsv"))

# 3. Compare the original 1.96 multiplier with a t interval from
# all four group variance contributions. Inspect the effect of a
# single library separately from that choice of reference.
series <- c(as.list(frank[1:3]),list(frag_RoM_farflank_sub=bg$RoM_bgsub,
                                    frag_local_enrichment=bg$RoM_local_enrichment))
kappa <- bind_rows(lapply(series,loss_difference,samples=samples),.id="series")
stopifnot(max(abs(kappa$interaction-kappa$pred_common_mean_kappa-kappa$algebraic_gap))<1e-12)
print(kappa[,c("series","kappa_diff","z_lo","z_hi","satt_df","t_lo","t_hi")])
leave <- list()
for (name in c("frag_RoM","frag_MoL_p1","frag_RoM_farflank_sub")) {
  leave[[name]] <- bind_rows(lapply(seq_len(nrow(samples)),function(i) {
    x <- loss_difference(series[[name]][-i],samples[-i,])
    data.frame(dropped=samples$sample[i],kappa_P12=x$kappa_P12,kappa_adult=x$kappa_adult,diff=x$kappa_diff)
  }))
}
omissions <- bind_rows(leave,.id="series")
write_precise(kappa,file.path(history_tables,"kappa.tsv"))
write_precise(omissions,file.path(history_tables,"kappa_loo.tsv"))
cat("Saved pooled and separate fits and",nrow(omissions),"fractional-loss omissions in",history_tables,"\n")
