# 81_joint_sites/section_81i_chromatin_by_band.R
# Are the two histone responses localized, including on other collection dates?
# Unit: a date-specific log2 ratio in a group for one measured band.
# Inputs: 80m allocation table, 81d weights, 81e library profiles and 81g choices.
# Outputs: 81_joint_sites/tables/{aggregate_marks,held_profiles,average_marks}.tsv.gz
# and selected/mark_weights.rds
# Working directory: research/R
# Rscript 81_joint_sites/section_81i_chromatin_by_band.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("81_joint_sites/mark_profiles.R")
data.table::setDTthreads(1L)
meta <- band_libraries()
masks <- panel_masks()
transfer <- assigned_weights()
dates <- read.delim(file.path(discord_tables,"splits.tsv"))
selection <- readRDS(file.path(panel_root,"date_members.rds"))
populations <- c("main","distal","one_peak","promoter","multi","full")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. A region may recur across date selections. Inspect the four
# group weights of individual peaks in the first analysis.
example <- selected_mass(selection[["main group"]])
print(head(example))
print(colSums(example))
center <- panel_marks("core")
summary <- pool_marks(center,example,meta)
print(filter(summary,assay=="adult_ub",group=="both"))
held <- held_profiles(center,meta,"ub",dates,selection[["main group"]])
print(filter(held,split==0L))

# 2. Repeat for ranked selections and the separate matched window
# populations. The previous matches have eight assignments, each
# contributing one eighth after limiting the genomic support.
weights <- list()
for (mask in populations) for (spec in c("group","rank")) {
  key <- paste(mask,spec)
  weights[[key]] <- selected_mass(selection[[key]])
}
for (mask in c("windows","profiles")) for (spec in unique(transfer$comparison))
  weights[[paste(mask,spec)]] <- matched_mass(transfer[transfer$comparison==spec, ],masks,mask)
saveRDS(weights,file.path(panel_root,"mark_weights.rds"))

# 3. The unadjusted summaries include all main collections. Held
# measurements use only unused dates of the selecting mark. In both
# cases each included date receives the same weight within an assay.
compare_bands <- function(zone) {
  measurement <- panel_marks(zone)
  pooled <- held <- list()
  for (key in names(weights)) {
    parts <- strsplit(key," ",fixed=TRUE)[[1]]
    mask <- parts[1]
    spec <- parts[2]
    if (mask=="full" && zone!="full") next
    if (!mask %in% c("profiles","multi") && !zone %in% main_bands) next
    pooled[[key]] <- data.frame(pool_marks(measurement,weights[[key]],meta),zone,mask,spec)
    if (!zone %in% main_bands || !mask %in% c("main","distal")) next
    for (mark in c("ub","ac"))
      held[[paste(key,mark)]] <- data.frame(held_profiles(measurement,meta,mark,dates,selection[[key]]),zone)
  }
  cat(zone,length(pooled),"populations and",length(held),"held-date contrasts\n")
  list(pooled=bind_rows(pooled),held=bind_rows(held))
}
results <- parallel::mclapply(all_bands,compare_bands,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1]]])
pooled <- bind_rows(lapply(results,"[[","pooled"))
reserved <- bind_rows(lapply(results,"[[","held"))
averages <- bind_rows(mutate(pooled,dates="all"),mutate(reserved,dates="held")) %>%
  group_by(mask,spec,group,zone,assay,dates) %>% summarise(n=n(),effect=mean(effect),.groups="drop")
print(averages %>% filter(mask=="distal",spec=="group",group=="both",
      assay %in% c("ub","ac"),dates=="held"))
write_precise(pooled,file.path(joint_tables,"aggregate_marks.tsv.gz"))
write_precise(reserved,file.path(joint_tables,"held_profiles.tsv.gz"))
write_precise(averages,file.path(joint_tables,"average_marks.tsv.gz"))
cat(nrow(pooled),"assay and collection summaries,",nrow(reserved),"held effects in",joint_tables,"\n")
