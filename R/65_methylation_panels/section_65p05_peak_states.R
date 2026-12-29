# 65_methylation_panels/section_65p05_peak_states.R
# Does a GST loss preferentially occur at a Polycomb-like peak?
# Unit    Each tested adult MeCP2-GST peak, including unassigned peaks.
# Inputs  66q1 DiffBind, 66s4 overlap flags, 65p04 transcript starts,
#         the same adult reference peak sets.
# Outputs 65_methylation_panels/tables/gst_states.rds, peak_state_rates.tsv,
#         peak_coordinate_changes.tsv.gz and peak_coordinate_summary.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p05_peak_states.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/chromatin_context.R")
peaks <- gst_input()
reference <- read.delim(file.path(assay_tables,"legacy62/state_labels.tsv.gz"))
tx <- read_panel_file("knownGene_starts.rds")$tx
chip <- setNames(lapply(names(chip_files),read_chip),names(chip_files))
stopifnot(identical(peaks$Chr,reference$Chr),all(peaks$Start==reference$Start),
          all(peaks$End==reference$End),!anyDuplicated(peaks[c("Chr","Start","End")]))

# 1. The peak-level comparison uses log2 Fold and the peak's own FDR.
# A below-threshold peak can still have a measurable effect. The third
# category is the historical label used for that comparator.
gst <- peaks %>% transmute(chr=Chr,start=Start,end=End,Fold,FDR,Conc,Conc_ctrl,
   SYMBOL,annotation,input_row,
   mecp2_class=case_when(FDR<alpha & Fold>0 ~ "MeCP2 Up",
                          FDR<alpha & Fold<0 ~ "MeCP2 Down",TRUE ~ "Not Significant"))
stopifnot(all(is.finite(gst$Fold)),all(is.finite(gst$FDR)),all(gst$end-gst$start+1==peaks$width))
gst$width <- peaks$width
print(table(standard_width=gst$width==401,gst$mecp2_class))
cat("Actual peak widths range from",min(gst$width),"to",max(gst$width),"bp\n")

# 2. Repeat the chromosome-wise endpoint calculation using each
# interval as reported. Compare every overlap against 66s4's genomic ranges, then
# retain CTCF and the count of overlapping H3K27me3 segments as well.
query <- gst[c("chr","start","end")]
historical <- endpoint_states(query,chip,tx)
flags <- as.data.frame(historical$counts>0L)
fields <- c(H3K27ac="ac",H3K27me3="me3",H3K4me1="k41",H3K4me3="k43",Bivalent="bivalent")
for (field in names(fields)) stopifnot(identical(flags[[field]],reference[[fields[field]]]))
stopifnot(identical(historical$nearest$chromatin_state,reference$chromatin_state),
          isTRUE(all.equal(historical$nearest$gap,reference$distance_to_tss)))
gst <- bind_cols(gst,flags) %>% mutate(dist_to_tss=historical$nearest$gap,
      chromatin_state=historical$nearest$chromatin_state,
      contains_tss=historical$nearest$contains_tss,n_me3=historical$counts$H3K27me3,
      pc_broad=chromatin_state %in% polycomb,pc_strict=chromatin_state %in% polycomb[1:2])

# 3. Separate the verifier's artificial shift of the DiffBind query
# from converting the reference BEDs. The test windows themselves are
# already closed and one-based. Only the first shift shortens them.
shifted <- endpoint_states(transform(query,start=start+1L),chip,tx)
gst$shifted_state <- shifted$nearest$chromatin_state
gst$bed_state <- reference$chromatin_state_bed
gst$me3_bed <- reference$me3_bed
changed <- gst %>% filter(chromatin_state!=shifted_state | chromatin_state!=bed_state |
                          H3K27me3!=me3_bed)
print(head(changed))
write_precise(changed,file.path(panel_dir,"peak_coordinate_changes.tsv.gz"))
differences <- data.frame(field=c(names(fields),"chromatin_state","pc_broad"),
   query=c(colSums(as.data.frame(shifted$counts[names(fields)]>0)!=flags[names(fields)]),
           sum(gst$chromatin_state!=gst$shifted_state),
           sum(gst$pc_broad!=(gst$shifted_state %in% polycomb))),
   reference=c(vapply(names(fields),function(k) sum(flags[[k]]!=reference[[paste0(fields[k],"_bed")]]),0),
           sum(gst$chromatin_state!=gst$bed_state),sum(gst$pc_broad!=(gst$bed_state %in% polycomb))))
print(differences)
write_precise(differences,file.path(panel_dir,"peak_coordinate_summary.tsv"))
saveRDS(gst,file.path(panel_dir,"gst_states.rds"))

# 4. Of all peaks in this state, what percentage loses signal?
# Conversely, what percentage of all losses has this state? These
# questions share a numerator but have different denominators.
categories <- c("MeCP2 Down","MeCP2 Up","Not Significant")
totals <- table(gst$mecp2_class)
per_state <- function(label) {
  d <- if (label=="ALL") gst else gst[gst$chromatin_state==label,]
  n <- nrow(d)
  counts <- table(factor(d$mecp2_class,levels=categories))
  shares <- 100*as.numeric(counts)/as.numeric(totals[categories])
  data.frame(chromatin_state=label,n_tested_peaks=n,n_down=counts[[1]],n_up=counts[[2]],
      n_below_threshold=counts[[3]],pct_down_of_tested=100*counts[[1]]/n,
      pct_up_of_tested=100*counts[[2]]/n,share_of_all_down_peaks_pct=shares[1],
      share_of_all_up_peaks_pct=shares[2],share_of_below_threshold_pct=shares[3],
      mean_log2_fold_all=mean(d$Fold),pct_fold_negative_all=100*mean(d$Fold<0),median_Conc=median(d$Conc))
}
rates <- bind_rows(lapply(c(state_order,"ALL"),per_state))
print(rates)
print(with(gst,table(pc_broad,mecp2_class)))
write_precise(rates,file.path(panel_dir,"peak_state_rates.tsv"))
cat("Saved",nrow(gst),"GST states and both denominators in",panel_dir,"\n")
