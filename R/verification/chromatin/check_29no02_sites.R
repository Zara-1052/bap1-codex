source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_normal_reference/tables"
scratch <- Sys.getenv("BAP1_NORMAL_REPLAY")
workbook <- new("worksheet_changes.tsv.gz")
genes <- new("coding_age_contrasts.tsv.gz")
stats <- new("normal_twofold.tsv")
groups <- list(all=rep(TRUE,nrow(genes)),expressed=genes$expressed,long=genes$expressed & genes$gene_bp>=100000L)
for (i in seq_len(nrow(stats))) {
   label <- stats$scale[i]
   group <- stats$group[i]
   tag <- paste(label,group,sep="_")
   original <- record(scratch,paste0(tag,".tsv.gz"))
   if (group=="submitted_rows") current <- workbook[,.(id=excel_row,log2_change)] else {
     take <- groups[[group]]
     current <- data.table(id=genes$id[take],log2_change=genes[[label]][take])
   }
   stopifnot(all(current$id==original$id))
   compare_tables(paste0("29no02_",tag),current,original,"id","log2_change",1e-8,
                 thresholds=list(log2_change=c(-1,0,1)))
}
cat(sum(stats$n),"individual outcomes checked\n")
