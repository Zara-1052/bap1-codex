# 81_joint_sites/section_81g_date_means.R
# Do the adult chromatin responses predict opposite changes in the local DNA measurements?
# Unit: an acetylation peak assigned on one of 36 overlapping collection splits.
# Inputs: 80m date selections, 81d support flags and DNA profiles.
# Outputs: 81_joint_sites/tables/{screening.tsv.gz,date_means.rds,date_summary.tsv,
# upup_exclusions.tsv.gz,initial_zero.tsv} and selected/date_members.rds
# Working directory: research/R
# Rscript 81_joint_sites/section_81g_date_means.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/descriptive_profiles.R")
data.table::setDTthreads(1L)
selections <- screen_calls()
masks <- panel_masks()
policies <- c("group","rank")
minimum_upup <- 20L
stopifnot(!anyDuplicated(selections[c("split","ref")]))

# 1. U means high ubiquitin and little acetylation change. A means
# acetylation loss and little ubiquitin change. Compare each with both
# responses and with neither. A separate up/up group tests two increases.
first <- split_membership(selections,masks,"main","group")
print(first$codes[first$codes$split==0L, ])
print(head(selections[first$chosen,c("split","ref","group","sel_ub","hold_ub","sel_ac","hold_ac")]))

# 2. The held date effects and control signals describe each selection
# before any DNA restriction on the small optional up/up group.
members <- summaries <- list()
for (mask in element_masks) for (policy in policies) {
  label <- paste(mask,policy)
  selected <- split_membership(selections,masks,mask,policy)
  input <- as.matrix(selections[selected$chosen,screen_fields])
  mean <- rowsum(input,selected$code)/selected$codes$n
  summaries[[label]] <- data.frame(selected$codes,mean,row.names=NULL)
  members[[label]] <- selected
}
screening <- bind_rows(summaries)
write_precise(screening,file.path(joint_tables,"screening.tsv.gz"))
saveRDS(members,file.path(panel_root,"date_members.rds"))

# 3. Diagnose the earlier failure. A promoter screen with one peak and
# zero typed signal cannot define the hydroxymethylated share. Keep
# the zero measurements in a separate table, without filling the ratio.
core <- pool_columns(panel_dna("core"))
promoter <- members[["promoter group"]]
amount <- as.matrix(Matrix::crossprod(promoter$incidence,core))/promoter$codes$n
failed <- which(typed_minimum(amount)<=0)
zero <- data.frame(promoter$codes[failed, ],amount[failed, ],row.names=NULL)
print(zero[c("split","group","n","P12_M_c0","P12_H_c0","adult_T_c0")])
write_precise(zero,file.path(joint_tables,"initial_zero.tsv"))
stopifnot(all(zero$group=="upup"),all(zero$n<minimum_upup))

# 4. Apply the original 20-peak safeguard to up/up only. A mask for
# all ten bands requires the full set of measurements even in the
# distant flanks. Full-peak support alone is used only on full peaks.
results <- removed <- list()
for (zone in all_bands) {
  y <- pool_columns(panel_dna(zone))
  for (label in names(members)) {
    a <- members[[label]]
    d <- a$codes
    mask <- d$mask[1]
    if (mask=="full" && zone!="full") next
    if (!zone %in% main_bands && mask!="multi") next
    if (any(!is.finite(y[masks[[mask]], ]))) stop("Missing measurement for ",zone," ",label)
    mu <- as.matrix(Matrix::crossprod(a$incidence,y))/d$n
    use <- d$n>=minimum_upup | d$group!="upup"
    key <- paste(zone,label)
    if (any(!use)) removed[[key]] <- data.frame(d[!use, ],zone,typed_min=typed_minimum(mu[!use, ,drop=FALSE]))
    results[[key]] <- data.frame(d[use, ],zone,summarize_pools(mu[use, ,drop=FALSE]),row.names=NULL)
  }
  cat(zone,"summarized\n")
}
per_split <- bind_rows(results)
exclusions <- bind_rows(removed)
print(exclusions %>% group_by(mask,spec) %>% summarise(omitted=n(),zero=sum(typed_min==0),.groups="drop"))
summary <- aggregate_profiles(per_split,c("spec","mask","group","zone"),"split")
print(summary %>% filter(mask=="main",spec=="group",zone %in% c("core","mid","outer")) %>%
      select(group,zone,n,P12_T,adult_T,adult_H,adult_share,CAC,CC))
saveRDS(per_split,file.path(joint_tables,"date_means.rds"))
write_precise(summary,file.path(joint_tables,"date_summary.tsv"))
write_precise(exclusions,file.path(joint_tables,"upup_exclusions.tsv.gz"))
cat(nrow(per_split),"date-level comparisons in",joint_tables,"\n")
