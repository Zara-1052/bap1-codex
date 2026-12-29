# 25_ring1b/section_25w4_figure7_rows.R
# Why are there three fewer RING1B loci in the Hi-C figure than in the review?
# Unit    One full-width peak, with its annotation and plot eligibility.
# Inputs  25w1 full-peak results, 25w3 four-pair call, laboratory workbook and Figure 7 sample sheet.
# Outputs 25_ring1b/tables/figure7/ matched and excluded rows, sample crosswalk and cohort counts.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25w4_figure7_rows.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_ring1b/ring_windows.R")
base <- "/data2/rs_256/hic/cool/paper"
workbook <- file.path(base,"reference/diffbind/fullpeak_diffbind/adult_Ring1B_annotated.xlsx")
roster <- file.path(base,"Figure7_ring1b/scripts/ring1b_samplesheet.csv")
root <- "25_ring1b/tables"
out <- file.path(root,"figure7")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
three <- fread(file.path(root,"lab_call.tsv.gz"))
four <- fread(file.path(root,"full_and_summits/four_pairs/full.tsv.gz"))
libraries <- fread(file.path(root,"libraries.tsv"))
listed <- fread(roster)
sheet <- as.data.table(readxl::read_excel(workbook,guess_max=20000L,na=c("NA","")))
sex_or_mt <- c("chrX","chrY","chrM","chrMT")

# 25w4.1  Match the figure sample sheet to physical libraries ----
# The figure PCA names the six August files. Its separate consensus
# BED is a PCA input. Panel B uses an annotated full-peak workbook.
map <- merge(libraries[,.(id,cond,pair,primary,bamReads)],listed,by="bamReads",all=TRUE)
print(map[,.(id,pair,primary,SampleID,cond,Condition)])
stopifnot(!anyDuplicated(map$bamReads),all(map$primary==!is.na(map$SampleID)),
          all(map[primary==TRUE,cond==Condition]))
write_precise(map,file.path(out,"libraries.tsv"))

# 25w4.2  Keep the two intervals on each annotation row distinct ----
# The first coordinates in the sheet describe the summit. Join on
# Peak_Chr, Peak_Start and Peak_End to recover the fitted full peak.
# Retain the original printed numbers and the unrounded refit values.
sheet[,annotation_row:=.I]
sheet[,peak:=full_key(Peak_Chr,Peak_Start,Peak_End)]
three[,peak:=full_key(seqnames,start,end)]
stopifnot(!anyDuplicated(sheet$peak),!anyDuplicated(three$peak),all(sheet$seqnames==sheet$Peak_Chr))
missing_peak <- sheet[!three,on="peak"]
missing_sheet <- three[!sheet,on="peak"]
print(missing_sheet[,.(peak,Fold,p.value,FDR)])
if (nrow(missing_peak)) {
  print(head(missing_peak))
  stop("A workbook entry lacks a full-peak fit")
}
annotation <- sheet[,.(annotation_row,peak,SYMBOL,summit_start=start,summit_end=end,
                        printed_fold=as.numeric(Fold),printed_p=as.numeric(p.value),
                        printed_fdr=as.numeric(FDR))]
matched <- merge(three,annotation,by="peak",all.x=TRUE)
matched[,plotted:=!is.na(annotation_row) & is.finite(printed_fold) & is.finite(printed_fdr) &
                            !seqnames %in% sex_or_mt]
matched[,autosomal:=seqnames %in% paste0("chr",1:19)]
matched[,reason:=fcase(is.na(annotation_row),"absent from workbook",seqnames %in% sex_or_mt,
                       "sex or mitochondrial chromosome",!plotted,"missing estimate",default="plotted")]
print(matched[,.(n=.N,losses=sum(FDR<.05 & Fold<0),gains=sum(FDR<.05 & Fold>0)),by=.(reason,autosomal)])
write_precise(matched,file.path(out,"full_map.tsv.gz"))
write_precise(missing_sheet,file.path(out,"no_annotation.tsv"))

# 25w4.3  Separate the stated and the actual denominators ----
# Removing only chrX, chrY, chrM and chrMT can leave random or
# unplaced contigs in the analysis. For an explicit autosomal result
# filter to chr1-19. No new testing enters this display-only comparison.
cohort <- function(label,x) {
  data.table(cohort=label,n=nrow(x),up=sum(x$FDR<.05 & x$Fold>0),down=sum(x$FDR<.05 & x$Fold<0),
             unchanged=sum(x$FDR>=.05))
}
summary <- rbind(cohort("three_pairs",three),cohort("four_pairs",four),
                 cohort("raw_no_sex_mt",matched[!seqnames %in% sex_or_mt]),
                 cohort("workbook_no_sex_mt",matched[plotted==TRUE]),
                 cohort("strict_autosomes",matched[autosomal==TRUE]))
print(summary)
print(matched[plotted==TRUE & autosomal==FALSE & FDR<.05,.(peak,SYMBOL,Fold,FDR)])
display <- matched[plotted==TRUE][order(annotation_row)]
display[,state:=fcase(printed_fdr<.05 & printed_fold>0,"Gained",
                      printed_fdr<.05 & printed_fold<0,"Lost",default="Unchanged")]
display[,minus_log10_fdr:=-log10(pmax(printed_fdr,1e-300))]
display[,fold_rounding:=abs(Fold-printed_fold)]
print(display[order(-fold_rounding)][1:3,.(peak,Fold,printed_fold,fold_rounding)])
write_precise(display,file.path(out,"volcano.tsv.gz"))
write_precise(summary,file.path(out,"cohorts.tsv"))
cat("Saved display rows, omitted peaks and three- and four-pair counts in",out,"\n")
