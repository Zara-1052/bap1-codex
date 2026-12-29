# 87_activity_history/section_87t16_collection_labels.R
# Does the written description agree with what happens after dropping a date?
# Unit: one refit of the Frank log2 late/early contrast and a P12 half-pair comparison.
# Inputs: 87t03, 87t04, 87t07 and 87t09 ratios, designs and date omissions.
# Outputs: tables/collection_wording.tsv, half_pair_effects.tsv and interpretation.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t16_collection_labels.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/age_effects.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
omitted <- read.delim(file.path(history_tables,"leave_one_out.tsv"))
half <- read.delim(file.path(history_tables,"half_ratios.tsv"))
fit <- read.delim(file.path(history_tables,"effects.tsv"))
enrichment <- read.delim(file.path(history_tables,"background_effects.tsv"))

# 1. The report described one residual df and loss of separation
# after dropping a P12 date. Determine df from the remaining design.
# The fitted table already used the correct df. Include a hypothetical
# interval using the written df so its consequence is explicit.
p12 <- filter(samples,stage=="P12")
report <- omitted %>% filter(analysis=="frank_late_early",estimator=="RoM",adjust=="collection",
                            term=="P12",kind=="collection",dropped %in% p12$collection)
recount <- bind_rows(lapply(report$dropped,function(date) {
  remaining <- filter(p12,collection!=date)
  design <- history_design(remaining$gt=="mut",remaining$collection)
  data.frame(dropped=date,libraries=nrow(design),parameters=qr(design)$rank,
             residual_df=nrow(design)-qr(design)$rank)
}))
checked <- report %>% left_join(recount,by="dropped",relationship="one-to-one") %>%
   transmute(dropped,delta,se,libraries,parameters,residual_df,df_in_fit=df,df_in_text=1,
             lo,hi,crosses_zero=lo<=0 & hi>=0,
             hypothetical_lo=delta-qt(.975,df_in_text)*se,
             hypothetical_hi=delta+qt(.975,df_in_text)*se)
print(checked)
stopifnot(all(checked$df_in_fit==checked$residual_df))

# 2. Quantify the historical extraction error directly at the age
# contrast. This uses proper pairs in both versions, never the older
# half-pair counts in the recommended analysis.
stopifnot(identical(p12$sample,half$sample))
design <- history_design(p12$gt=="mut",p12$collection)
paired <- bind_rows(half=with_interval(coefficient(half$late_early_log2_half,design)),
                    full=with_interval(coefficient(half$late_early_log2_full,design)),.id="pairs")
paired$change_from_half <- paired$delta-paired$delta[1]
print(paired)

# 3. Other qualitative summaries use different denominators.
# Compare the reported sensitivity of the two fragment filters
# across all rows as well as the two highlighted comparisons.
changes <- fit %>% select(filter,analysis,estimator,adjust,term,delta) %>%
   tidyr::pivot_wider(names_from=filter,values_from=delta) %>%
   mutate(difference=abs(all-unique))
main <- filter(changes,analysis %in% c("frank_late_early","history_all_measured_Frank_minus_Zhao"))
compact <- filter(fit,filter=="unique",adjust=="collection",estimator=="RoM",
                analysis=="history_all_measured_Frank_minus_Zhao")
p12_fraction <- with(compact,delta[term=="P12"]/delta[term=="adult"])
height <- enrichment %>% filter(statistic %in% c("RoM_core","RoM_core_adjusted_for_enrichment"),
                   adjust!="unadjusted",term!="interaction") %>% select(term,statistic,delta) %>%
    tidyr::pivot_wider(names_from=statistic,values_from=delta) %>%
    mutate(attenuation=1-RoM_core_adjusted_for_enrichment/RoM_core)
interpretation <- data.frame(metric=c("P12 fraction of adult history effect",
         "largest absolute change for all pairs across all fits",
         "largest absolute change for all pairs in the two main comparisons",
         paste(height$term,"fraction absorbed by enrichment")),
         value=c(p12_fraction,max(changes$difference),max(main$difference),height$attenuation))
print(interpretation)
write_precise(checked,file.path(history_tables,"collection_wording.tsv"))
write_precise(paired,file.path(history_tables,"half_pair_effects.tsv"))
write_precise(interpretation,file.path(history_tables,"interpretation.tsv"))
cat("Saved collection labels and the extraction comparison in",history_tables,"\n")
