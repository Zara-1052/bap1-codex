# 44_valleys/section_44p_cortical_chromatin.R
# Does cortical chromatin also differ at these early-only summits?
# Unit: a summit with complete coverage for all 12 tracks.
# Inputs: 44g states, 44h Li reference regions and 46u native-assembly signal.
# Outputs: 44_valleys/tables/{chromatin_at_anchors,external_chromatin}.tsv.gz
# and cortical_track_support.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44p_cortical_chromatin.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/cortical_comparisons.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/properties.rds")
assignments <- readRDS(file.path(tables,"fate_assignments.rds"))
labels <- data.table::fread(file.path(tables,"li_labels.tsv.gz"),data.table=FALSE)
tracks <- data.table::fread("46_ring_dna/tables/external_signal.tsv.gz",na.strings="NA",data.table=FALSE)
identity <- c("panel","row","chrom","center")
samples <- c("P39_me3_WT1","P39_me3_WT2","P39_me3_KO1","P39_me3_KO2","P18_FLAG","P18_IN",
             "P21_DNMT3A","P21_DNMT3A_dN","P21_Neu_me3","P21_Neu_U","P21_Neu_k4","P21_Neu_IN")
for (name in identity) stopifnot(all(labels[[name]]==sites[[name]]),all(tracks[[name]]==sites[[name]]))

# 1. Region labels measure fractions of summits. For ChIP include both
# native units and log2 signal differences, with an offset of 0.25.
values <- as.data.frame(lapply(labels[setdiff(names(labels),identity)],as.numeric))
for (window in c("core","near","broad")) {
  fields <- paste(samples,window,sep="_")
  values[fields] <- tracks[fields]
  log_signal <- function(label) log2(tracks[[paste(label,window,sep="_")]]+.25)
  me3 <- (log_signal("P39_me3_KO1")+log_signal("P39_me3_KO2")-
          log_signal("P39_me3_WT1")-log_signal("P39_me3_WT2"))/2
  values[[paste0("Li_H3K27me3_",window)]] <- me3
  values[[paste0("Gu_flag_input_",window)]] <- log_signal("P18_FLAG")-log_signal("P18_IN")
  values[[paste0("Gu_dN_occupancy_",window)]] <- log_signal("P21_DNMT3A_dN")-log_signal("P21_DNMT3A")
  for (mark in c("me3","U","k4"))
    values[[paste0("Gu_",mark,"_input_",window)]] <-
      log_signal(paste0("P21_Neu_",mark))-log_signal("P21_Neu_IN")
}
ok <- rowSums(!is.finite(as.matrix(values)))==0
print(table(sites$panel,ok))
write_precise(bind_cols(sites[identity],values),file.path(tables,"chromatin_at_anchors.tsv.gz"))

# 2. Evaluate the same activity and writer contrasts as 44o, this time
# conditioning on track coverage alone. The assays have different ages.
results <- list()
for (early in 1:2) for (late in 1:2) {
  sets <- cortical_populations(sites,assignments,early,late)
  results[[length(results)+1L]] <- split_contrasts(values,ok,sites$chrom,sets)
}
contrasts <- summarize_cortical(results,"tracks","native")
print(filter(contrasts,category=="group",panel=="ring",state=="early_only",
            group %in% c("R_gain","R_below"),
            measure %in% c("Li_H3K27me3_near","Gu_dN_occupancy_near","P39_cKO_hypo_401")) %>%
        select(group,n_min,n_max,measure,value,lo,hi))
write_precise(contrasts,file.path(tables,"external_chromatin.tsv.gz"))
write_precise(cortical_support(results,"tracks","native"),file.path(tables,"cortical_track_support.tsv"))
cat(nrow(contrasts),"cortical observations and contrasts in",tables,"\n")
