# Rscript verification/contacts/check_92o1.R
source("verification/contacts/compare.R")
root <- "../reviews/opus_audit/upstream"
p <- "92_provenance/tables/overlay"
x <- fread(file.path(p,"full_peak_keys.tsv.gz"))
checks <- list()
expected <- fread(file.path(root,"results/diffbind_overlay_check.tsv"))
checks$overlay <- check_columns(fread(file.path(p,"overlay_check.tsv")),expected,
       "complete overlay call classes",keys="cls",tolerance=1e-13,exact=setdiff(names(expected),c("fold_min","fold_max","fdr_max")))
# Compare each shared interval and each export-only interval on the
# independently retained 31a read. No tolerance for any input cell.
key <- c("chrom","start","end")
b <- readRDS("31_panels/tables/paper_peaks.rds")$adult$K119ub
checks$sheet <- check_columns(x[on_sheet & autosomal],
       b[,.(chrom=Peak_Chr,start=Peak_Start,end=Peak_End,sheet_row=source_row,
            summit_start=start,summit_end=end,Fold,FDR,cls=ifelse(sign==0,"invariant",ifelse(sign>0,"up","down")))],
       "31a workbook",keys=key)
b <- readRDS("31_panels/tables/adult_tests.rds")$K119ub
checks$export <- check_columns(x[in_export & autosomal],
       b[,.(chrom=Peak_Chr,start=Peak_Start,end=Peak_End,test_row=source_row,full_Fold=Fold,
            full_FDR=FDR,test_cls=ifelse(sign==0,"invariant",ifelse(sign>0,"up","down")))],
       "31a laboratory tests",keys=key)
checks$alignment <- check_columns(fread(file.path(p,"coordinate_shift.tsv.gz"))[,.(aligned50=sum(changed)),by=cls],
        data.table(cls=c("up","down","invariant"),aligned50=c(346L,110L,366L)),"affected starts",keys="cls")
# The saved previews show the first 24 data records after each header.
# The original printed only the first 12 cells.
log <- readLines(file.path(root,"logs/diffbind_overlay_check.log"))
previews <- readRDS(file.path(p,"sheet_previews.rds"))
stopifnot(identical(names(previews),c("Output","Significant","Upregulated","Downregulated")))
header <- grep("^Output header:",log,value=TRUE)
cols <- strsplit(gsub("['\\[\\]]","",sub("Output header: ","",header),perl=TRUE),", ")[[1L]]
checks$columns <- check_columns(fread(file.path(p,"workbook_fields.tsv")),data.table(field=cols),"column names")
for (tab in setdiff(names(previews),"Output")) {
    i <- grep(paste0("^--- sheet ",tab,":"),log)
    rows <- log[i+2:25]
    old <- fread(text=paste(gsub("^ +\\[|\\]$|'", "",rows),collapse="\n"),header=FALSE,sep=",",strip.white=TRUE)
    current <- as.data.table(previews[[tab]])
    setnames(old,names(current))
    checks[[tab]] <- check_columns(current,old,paste("first printed rows",tab),tolerance=1e-13)
}
write_comparisons(checks,"92o1.tsv")
