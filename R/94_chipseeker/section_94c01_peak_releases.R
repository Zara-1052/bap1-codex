# 94_chipseeker/section_94c01_peak_releases.R
# Do the annotated workbooks and the earlier tables represent the same tested peaks?
# Unit    One assay row, preserving its sheet and file position.
# Inputs  Seven November 2026 DiffBind workbooks, eight earlier 401 bp
#         reports and four adult full-peak text exports.
# Outputs 94_chipseeker/inputs/{A,B,T}_*.rds and tables/{inputs_inventory,
#         sheet_counts,concentration_signs}.tsv, sheet_membership.tsv.gz.
# From research/R on EC2 in mariner_env run
# Rscript 94_chipseeker/section_94c01_peak_releases.R

suppressPackageStartupMessages({library(data.table);library(readxl)})
source("94_chipseeker/annotation_files.R")
example <- "adult_H2AK119ub"
wanted <- c("Output","Significant","Upregulated","Downregulated")
classes <- c("all","significant","up","down")

# 1. Keep every nonempty workbook row. Several peaks can refer to
# the same summit, so include both windows in the sheet identity.
# Force gene identifiers to text to preserve original spelling.
read_sheet <- function(path,tab) {
  types <- rep("numeric",26L)
  types[c(1,5,6,15,21,22,24,25,26)] <- "text"
  x <- as.data.frame(read_xlsx(path,sheet=tab,col_types=types,trim_ws=FALSE,
                                na="",.name_repair="minimal"))
  x$sheet_row <- seq_len(nrow(x))+1L
  d <- x[rowSums(!is.na(x[1:26]))>0,,drop=FALSE]
  stopifnot(!anyNA(d$Fold),!anyNA(d$FDR))
  d
}
full_key <- function(d) paste(peak_key(d),window_key(d),sep="@")
select_rows <- function(x,type) {
  switch(type,all=rep(TRUE,nrow(x)),significant=x$FDR<threshold,
               up=x$FDR<threshold & x$Fold>0,down=x$FDR<threshold & x$Fold<0)
}
first <- read_sheet(source_file("B",example),"Output")
print(first[1:2,])
print(table(signal_class(first)))
print(head(first[duplicated(window_key(first)),c("Peak_Chr","Peak_Start","Peak_End","start","end","Fold")]))
# Disambiguate repeated full-coordinate pairs by within-key order.
identity_rows <- function(d) {
  ids <- data.table(key_id=full_key(d))
  ids[,copy_index:=seq_len(.N),by=key_id]
  paste(ids$key_id,ids$copy_index,sep="@")
}

# 2. Classify from the Output sheet before consulting the three
# subsets. Join the actual identifiers, not just the sheet sizes.
versions <- fits <- membership <- sheet_counts <- list()
metadata <- function(gen,label,d,path) {
  kind <- switch(gen,B="B_workbook",A="A_summits200",T="B_text_export")
  stopifnot(!anyNA(d$FDR),!anyNA(d$Fold),!any(d$FDR<0 | d$FDR>1))
  data.frame(set=kind,label,path,sha256=digest::digest(path,algo="sha256",file=TRUE),
       rows=nrow(d),fdr_up=sum(select_rows(d,"up")),fdr_down=sum(select_rows(d,"down")))
}
check_direction <- function(gen,label,d) {
  # A headerless file names only the first and second groups. Preserve
  # this diagnostic separately from the interpretation of that contrast.
  delta <- d$Conc_mut-d$Conc_ctrl
  same <- sign(delta)==sign(d$Fold)
  called <- d$FDR<threshold
  data.frame(gen,label,n=nrow(d),positive=sum(d$Fold>0),zero=sum(d$Fold==0),
      disagrees=sum(!same),disagrees_called=sum(!same & called),
      max_abs_difference=max(abs(d$Fold-delta)),r=cor(d$Fold,delta))
}
for (label in later) {
  path <- source_file("B",label)
  tabs <- excel_sheets(path)
  stopifnot(setequal(tabs,wanted))
  sheets <- setNames(lapply(tabs,function(tab)
      if (tab=="Output" && label==example) first else read_sheet(path,tab)),tabs)
  x <- sheets$Output
  x$row <- seq_len(nrow(x))-1L
  x$cls <- signal_class(x)
  sizes <- vapply(sheets,nrow,integer(1))
  for (j in seq_along(wanted)) {
    tab <- wanted[j]
    y <- sheets[[tab]]
    chosen <- x[select_rows(x,classes[j]),]
    a <- identity_rows(chosen)
    b <- identity_rows(y)
    i <- match(b,a)
    if (length(a)!=length(b) || anyNA(i) || anyDuplicated(i)) {
      print(head(setdiff(a,b))); print(head(setdiff(b,a)))
      stop("Different peak identities in ",label," ",tab)
    }
    stopifnot(all(y$Fold==chosen$Fold[i]),all(y$FDR==chosen$FDR[i]))
    tag <- paste(label,tab)
    membership[[tag]] <- data.frame(label,tab,source_row=chosen$row[i],sheet_row=y$sheet_row)
    sheet_counts[[tag]] <- data.frame(label,tab,n=nrow(y),reordered=sum(i!=seq_along(i)),
          duplicate_summits=sum(duplicated(window_key(y))),duplicate_full=sum(duplicated(peak_key(y))))
  }
  meta <- metadata("B",label,x,path)
  meta$sheets <- paste(paste(names(sizes),sizes,sep=":"),collapse=";")
  meta$sheet_Upregulated <- sizes[["Upregulated"]]
  meta$sheet_Downregulated <- sizes[["Downregulated"]]
  versions[[paste("B",label)]] <- meta
  fits[[paste("B",label)]] <- check_direction("B",label,x)
  saveRDS(x,input_path("B",label))
  cat(label,nrow(x),"tested,",meta$fdr_up,"up and",meta$fdr_down,"down\n")
}
write_precise(rbindlist(membership),file.path(table_dir,"sheet_membership.tsv.gz"))
write_precise(rbindlist(sheet_counts),file.path(table_dir,"sheet_counts.tsv"))

# 3. The old reports tested 401 bp windows directly. The text exports
# of the later adult analysis also contain full peaks without a summit.
# Keep the earlier run versions and the missing rows distinguishable.
columns <- c("seqnames","start","end","width","strand","Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR")
for (label in names(prior)) {
  path <- source_file("A",label)
  d <- read.delim(path,header=FALSE,col.names=columns,check.names=FALSE,quote="")
  d$row <- seq_len(nrow(d))-1L
  d$cls <- signal_class(d)
  meta <- metadata("A",label,d,path)
  meta$widths <- paste(head(sort(unique(d$width)),5),collapse=";")
  versions[[paste("A",label)]] <- meta
  fits[[paste("A",label)]] <- check_direction("A",label,d)
  saveRDS(d,input_path("A",label))
}
for (label in names(text_stems)) {
  path <- source_file("T",label)
  d <- read.delim(path,header=TRUE,quote="",check.names=FALSE,na.strings=c("NA",""))
  d$row <- seq_len(nrow(d))-1L
  d$cls <- signal_class(d)
  meta <- metadata("T",label,d,path)
  meta$no_summit <- sum(is.na(d$Summit_Chr))
  versions[[paste("T",label)]] <- meta
  fits[[paste("T",label)]] <- check_direction("T",label,d)
  saveRDS(d,input_path("T",label))
}
manifest <- rbindlist(versions,fill=TRUE)
direction <- rbindlist(fits,fill=TRUE)
print(manifest[,.(set,label,rows,fdr_up,fdr_down,no_summit)])
print(direction)
write_precise(manifest,file.path(table_dir,"inputs_inventory.tsv"))
write_precise(direction,file.path(table_dir,"concentration_signs.tsv"))
cat("Saved",nrow(manifest),"input releases in",inputs,"and all sheet identities in",table_dir,"\n")
