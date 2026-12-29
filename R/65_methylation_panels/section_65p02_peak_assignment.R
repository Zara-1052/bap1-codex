# 65_methylation_panels/section_65p02_peak_assignment.R
# Does an assigned MeCP2-GST peak support a gain, a loss or neither?
# Unit    One named adult symbol and all of its assigned DiffBind peaks.
# Inputs  66q1 complete GST annotation in the original order.
# Outputs 65_methylation_panels/tables/{mecp2_gene_level_all_assigned,
#         nearest_candidates}.tsv.gz and unassigned_peaks.tsv.gz.
# From research/R run   Rscript 65_methylation_panels/section_65p02_peak_assignment.R

suppressPackageStartupMessages(library(data.table))
source("65_methylation_panels/panel_inputs.R")
peaks <- as.data.table(gst_input())
dir.create(panel_dir,recursive=TRUE,showWarnings=FALSE)
example_gene <- "Plcb1"
stopifnot(!anyDuplicated(peaks,by=c("Chr","Start","End")))

# 1. Assignment precedes the DNA comparison. A missing symbol removes a
# peak from this gene table only. It remains eligible for the peak analysis.
unassigned <- peaks[is.na(SYMBOL) | SYMBOL=="",.(input_row,Chr,Start,End,Fold,FDR)]
named <- peaks[!is.na(SYMBOL) & SYMBOL!=""]
stopifnot(nrow(named)+nrow(unassigned)==nrow(peaks),all(is.finite(named$distanceToTSS)),
          all(is.finite(named$Fold)),all(named$FDR>=0 & named$FDR<=1))
named[, distance := abs(distanceToTSS)]
named[, nearest := distance==min(distance),by=SYMBOL]
nearest_candidates <- named[nearest==TRUE,.(gene=SYMBOL,input_row,Chr,Start,End,Fold,FDR,
                                             annotation,distanceToTSS)]
nearest_candidates[, chosen := !duplicated(gene)]
chosen <- nearest_candidates[chosen==TRUE,.(gene,mecp2_nearest_fold=Fold,mecp2_nearest_fdr=FDR,
                      GST_peak_chr=Chr,GST_peak_start=Start,GST_peak_end=End,
                      GST_annotation=annotation,GST_distance_to_TSS=distanceToTSS)]
print(nearest_candidates[gene==example_gene])
cat(nrow(unassigned),"unassigned peaks and",sum(table(nearest_candidates$gene)>1L),
    "ties resolved by the first source row\n")

# 2. Retain the nearest peak's sign with its own FDR. The weighted
# average uses the linear concentration obtained from the log2 column.
# It describes all peaks and has no p value of its own.
named[, weight := 2^Conc]
stopifnot(all(is.finite(named$weight) & named$weight>0))
counts <- named[,.(mecp2_n_peaks=.N,mecp2_n_up=sum(FDR<alpha & Fold>0),
                   mecp2_n_down=sum(FDR<alpha & Fold<0),mecp2_mean_fold=mean(Fold),
                   mecp2_weighted_fold=sum(weight*Fold)/sum(weight)),by=.(gene=SYMBOL)]
all_assigned <- merge(counts,chosen,by="gene")
stopifnot(!anyDuplicated(all_assigned$gene),nrow(all_assigned)==nrow(counts))
all_assigned[, GST_nearest_direction := fcase(mecp2_nearest_fdr>=alpha,"below_threshold",
          mecp2_nearest_fold>0,"gain",mecp2_nearest_fold<0,"loss",default="zero")]
all_assigned[, GST_any_direction := fcase(mecp2_n_up>0 & mecp2_n_down>0,"both",
          mecp2_n_up>0,"gain_only",mecp2_n_down>0,"loss_only",default="below_threshold")]
print(with(all_assigned,table(GST_nearest_direction,GST_any_direction)))
print(all_assigned[gene==example_gene])
write_precise(all_assigned,file.path(panel_dir,"mecp2_gene_level_all_assigned.tsv.gz"))
write_precise(nearest_candidates,file.path(panel_dir,"nearest_candidates.tsv.gz"))
write_precise(unassigned,file.path(panel_dir,"unassigned_peaks.tsv.gz"))
cat("Saved",nrow(all_assigned),"assigned genes in",panel_dir,"\n")
