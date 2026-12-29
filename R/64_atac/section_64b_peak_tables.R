# 64_atac/section_64b_peak_tables.R
# Which ATAC intervals generated the reported number of accessibility changes?
# Unit    One tested DiffBind row from each full-width, summit and earlier run.
# Inputs  Laboratory peak text, two annotated workbooks and two prior DiffBind exports.
# Outputs 64_atac/tables/{reports.rds,runs.tsv,missing_summits.tsv,fullpeak.saf,
#         universe_fullpeak_autosomal.tsv.gz,universe_summit_autosomal.tsv.gz}.
# From research/R in mariner_env run   Rscript 64_atac/section_64b_peak_tables.R

source("shared/precision.R")
out <- "64_atac/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
paths <- c(
  full=file.path(lab,"hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"),
  workbook=file.path(lab,"hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_ATAC_annotated.xlsx"),
  summit=file.path(lab,"hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx"),
  early=file.path(lab,"workdir/DPA/original/ATAC_adult_2_BAP1/ATAC_adult_2_BAP1_diffbind_results.txt"),
  early_summit=file.path(lab,"workdir/DPA/original/ATAC_summits_adult_BAP1/ATAC_adult_BAP1_diffbind_results.txt"))
data.table::setDTthreads(1L)
autosomes <- paste0("chr",1:19)
key <- function(chr,start,end) paste0(chr,":",start,"-",end)
stopifnot(all(file.exists(paths)))
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 1. The text export is ordered by significance. Its zero-based
# row number joins the count matrix and the independent SAF.
# Keep the original start field as written. The consequences of
# treating a BED start as one-based are tested separately in 64f.
full <- read.delim(paths["full"],na.strings=c("NA",""))
full$rid <- seq_len(nrow(full))-1L
full$interval <- with(full,key(Peak_Chr,Peak_Start,Peak_End))
stopifnot(!anyDuplicated(full$interval),all(full$Peak_End-full$Peak_Start+1L==full$width))
print(head(full))
saf <- with(full,data.frame(GeneID=paste0("r",rid),Chr=Peak_Chr,Start=Peak_Start,End=Peak_End,Strand="+"))
data.table::fwrite(saf,file.path(out,"fullpeak.saf"),sep="\t")
write_precise(full,file.path(out,"fullpeak_lab.tsv.gz"))

# 2. The annotated full-peak sheet omits some peaks without
# appended summits. Match by the full span, never by summit alone.
annotations <- as.data.frame(readxl::read_excel(paths["workbook"],sheet="Output",
    col_types=c("text",rep("numeric",3),"text","text",rep("numeric",8),"text",rep("skip",11))))
annotations$interval <- with(annotations,key(Peak_Chr,Peak_Start,Peak_End))
j <- match(full$interval,annotations$interval)
stopifnot(!anyDuplicated(annotations$interval),!anyNA(match(annotations$interval,full$interval)))
missing <- full[is.na(j),]
print(table(missing_summit=is.na(full$Summit_Start),missing_sheet=is.na(j)))
print(subset(missing,FDR<.05))
write_precise(missing,file.path(out,"missing_summits.tsv"))
annotations$rid <- match(annotations$interval,full$interval)-1L

# 3. The plotted summit table is a separate run, not a column
# selection from the first table. A minority of its windows merged.
summit <- as.data.frame(readxl::read_excel(paths["summit"],sheet="ATAC_all_annotated",
           col_types=c("text",rep("numeric",3),"text",rep("numeric",6),"text",rep("skip",11))))
summit$rid <- seq_len(nrow(summit))-1L
summit$interval <- with(summit,key(seqnames,start,end))
stopifnot(!anyDuplicated(summit$interval),all(summit$end-summit$start+1L==summit$width))
merged <- subset(summit,width!=401L)
print(table(merged$FDR<.05,sign(merged$Fold)))
write_precise(merged,file.path(out,"merged_summits.tsv"))
old <- lapply(paths[c("early","early_summit")],function(f)
  read.delim(f,header=FALSE,col.names=c("chr","start","end","width","strand",
             "Conc","Conc_mut","Conc_ctrl","Fold","p","FDR")))
reports <- c(list(full=full,workbook=annotations,summit=summit),old)
saveRDS(reports,file.path(out,"reports.rds"))

# 4. Report proportions among all tested regions as well as the
# distinct proportion of gains among significant regions.
run_summary <- function(x,name) {
  significant <- x$FDR<.05
  up <- sum(significant & x$Fold>0)
  down <- sum(significant & x$Fold<0)
  width <- if (name=="workbook") x$Peak_End-x$Peak_Start+1L else x$width
  data.frame(run=name,source=unname(paths[name]),rows=nrow(x),sig=sum(significant),
    inclusive=sum(x$FDR<=.05),up,down,pct_up=100*up/nrow(x),pct_down=100*down/nrow(x),
    pct_sig=100*sum(significant)/nrow(x),up_share_of_sig=up/sum(significant),
    median_fold_all=median(x$Fold),width_min=min(width),width_max=max(width),
    width_lt150=sum(width<150),width_401=sum(width==401))
}
summary <- do.call(rbind,Map(run_summary,reports,names(reports)))
print(summary[setdiff(names(summary),"source")])
write_precise(summary,file.path(out,"runs.tsv"))

# 5. The fragment Parquets cover only autosomes. Retain each
# original row ID, including gaps after removing chrX and chrY.
f <- subset(full,Peak_Chr %in% autosomes,select=c(rid,Peak_Chr,Peak_Start,Peak_End,Fold,FDR,Conc_ctrl,Conc_mut))
names(f)[2:4] <- c("chr","start","end")
s <- subset(summit,seqnames %in% autosomes,select=c(rid,seqnames,start,end,Fold,FDR,Conc_ctrl,Conc_mut,annotation))
names(s)[2] <- "chr"
write_precise(f,file.path(out,"universe_fullpeak_autosomal.tsv.gz"))
write_precise(s,file.path(out,"universe_summit_autosomal.tsv.gz"))
cat("Saved",nrow(f),"full peaks and",nrow(s),"summit intervals on autosomes in",out,"\n")
