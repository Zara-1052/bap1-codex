# 92_provenance/section_92o1_overlay_members.R
# Do the gain, loss and invariant overlays represent the original adult H2AK119ub calls?
# Unit  full-width DiffBind peak, including sex chromosomes and unplaced scaffolds
# Inputs  laboratory workbook and text export, early-modality overlay BEDs
# Outputs  92_provenance/tables/overlay/ with workbook identities, class membership,
#          every exclusion and converted BED coordinates
# Working directory  research/R. Rscript 92_provenance/section_92o1_overlay_members.R

suppressPackageStartupMessages({library(data.table);library(readxl)})
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
repos <- "/data2/codex/repos"
workbook <- "/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_H2AK119ub_annotated.xlsx"
overlay <- file.path(repos,"early-modality/data/PI/adult")
raw <- file.path(repos,"mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
out <- "92_provenance/tables/overlay"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
key <- c("chrom","start","end")
alpha <- .05

# 92o1.1  Verify the columns before defining the unit ---------------------
# 31a reads autosomal rows for the paper panel. Here keep other contigs
# until the source of each missing row is clear. The first coordinates
# describe a summit annotation. Peak_* columns describe the tested region.
sheets <- excel_sheets(workbook)
previews <- setNames(lapply(sheets,function(tab) read_xlsx(workbook,sheet=tab,range="A1:L25")),sheets)
headers <- names(read_xlsx(workbook,sheet="Output",range="A1:Z1"))
print(headers)
saveRDS(previews,file.path(out,"sheet_previews.rds"))
write_precise(data.table(position=seq_along(headers),field=headers),file.path(out,"workbook_fields.tsv"))
paper <- as.data.table(read_xlsx(workbook,sheet="Output",range=cell_cols("A:N")))
paper[,sheet_row:=.I+1L]
no_peak <- paper[is.na(Peak_Chr)]
paper <- paper[!is.na(Peak_Chr)]
test <- fread(raw)
test[,test_row:=.I+1L]
assign_class <- function(fdr,fold) {
    fcase(fdr<alpha & fold>0,"up",fdr<alpha,"down",default="invariant")
}
work <- paper[,.(chrom=Peak_Chr,start=as.integer(Peak_Start),end=as.integer(Peak_End),
           sheet_row,summit_start=start,summit_end=end,Fold,FDR,cls=assign_class(FDR,Fold))]
export <- test[,.(chrom=Peak_Chr,start=Peak_Start,end=Peak_End,test_row,
         full_Fold=Fold,full_FDR=FDR,test_cls=assign_class(FDR,Fold))]
stopifnot(!anyNA(work$Fold),!anyNA(work$FDR),!anyDuplicated(work,by=key),
          !anyDuplicated(export,by=key),!anyNA(export$test_cls))
print(work[,.(n=.N,zero=sum(Fold==0),smallest_absolute_fold=min(abs(Fold))),by=cls])

# 92o1.2  Match the archived files on the *as-written* coordinates ----------
# A row need not occur in all three releases. Count full-width identities
# before asking about overlap on a genomic grid. A change in the direction
# classes would be visible even if the same number of intervals survived.
read_overlay <- function(id) {
    path <- file.path(overlay,paste0("K119ub_fullpeak_",id,".bed"))
    bed <- fread(path,header=FALSE,select=1:3,col.names=key)
    bed[,`:=`(overlay_cls=id,bed_row=.I)]
}
beds <- rbindlist(lapply(c("up","down","invariant"),read_overlay))
stopifnot(!anyDuplicated(beds,by=key))
matched <- merge(merge(work,export,by=key,all=TRUE),beds,by=key,all=TRUE)
matched[,`:=`(autosomal=chrom %in% mouse_autosomes,on_sheet=!is.na(sheet_row),
             in_export=!is.na(test_row),in_bed=!is.na(bed_row))]
matched[,corrected_start:=start-1L]
disagree <- matched[!on_sheet | !in_export | !in_bed | cls!=test_cls | cls!=overlay_cls]
print(disagree[,.N,by=.(on_sheet,in_export,in_bed,autosomal)])
summary <- rbindlist(lapply(c("up","down","invariant"),function(label) {
    b <- matched[overlay_cls==label]
    x <- matched[cls==label]
    data.table(cls=label,bed_rows=nrow(b),bed_autosomal=sum(b$autosomal),
       workbook_rows_in_class=nrow(x),workbook_rows_in_class_autosomal=sum(x$autosomal),
       bed_rows_matching_class=sum(b$cls==label,na.rm=TRUE),
       bed_rows_in_workbook_any_class=sum(b$on_sheet),
       class_rows_missing_from_bed=sum(!x$in_bed | x$overlay_cls!=label),
       fold_min=min(x$Fold),fold_max=max(x$Fold),fdr_max=max(x$FDR))
}))
print(summary)
write_precise(no_peak,file.path(out,"no_peak.tsv"))
write_precise(matched,file.path(out,"full_peak_keys.tsv.gz"))
write_precise(disagree,file.path(out,"unmatched.tsv"))
write_precise(summary,file.path(out,"overlay_check.tsv"))

# 92o1.3  Distinguish a coordinate identity test from a BED overlap --------
# The BEDs contain the workbook's inclusive start. For a zero-based
# interval subtract one from the start only. Painting into 50 bp bins can
# change only where start itself was a multiple of 50.
affected <- matched[in_bed==TRUE,.(chrom,start,end,cls,corrected_start,
                 earlier_bin=start%/%50L,corrected_bin=corrected_start%/%50L)]
affected[,changed:=earlier_bin!=corrected_bin]
print(affected[,.(sites=.N,changed=sum(changed)),by=cls])
write_precise(affected,file.path(out,"coordinate_shift.tsv.gz"))
cat("Saved",nrow(matched),"full-width keys and",nrow(disagree),"unmatched observations in",out,"\n")
