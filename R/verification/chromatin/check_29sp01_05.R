source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_specificity/tables"
source("29_specificity/reference_panels.R")
# Nulls in heterogeneous Parquet columns may be represented as
# list entries by the Arrow to R conversion.
original <- function(name) {
  x <- as.data.table(read_parquet(file.path(series_dir,paste0(name,".parquet"))))
  for (name in names(x)[vapply(x,is.list,TRUE)]) {
    v <- x[[name]]
    stopifnot(all(vapply(v,function(z)is.null(z) || is.logical(z),TRUE)))
    set(x,j=name,value=vapply(v,function(z)if (is.null(z)) NA else z,TRUE))
  }
  x
}
# Integer membership and float32 stored profile heights must be
# exact. A 1e-9 absolute bound for transcription, normalized ChIP
# and RNA allows for independent summation and decimal conversion.
for (name in c("regions","public_windows")) {
  x <- readRDS(file.path(out,paste0(name,".rds")))
  y <- original(name)
  stopifnot(identical(x$landmark,y$landmark),identical(x$part,y$part))
  a <- as.matrix(x[,..names_all])
  b <- as.matrix(y[,..names_all])
  if (!all(a==b)) {
    err <- which(a!=b,arr.ind=TRUE)
    print(head(data.table(key=x$landmark[err[,1]],track=names_all[err[,2]],fresh=a[err],archived=b[err])))
    stop(nrow(err)," laboratory heights differ")
  }
  cat(name,length(a),"heights exact\n")
  continuous <- intersect(c("wb_ctrl","wb_mut","wb_lfc","te_base","te_lfc","rna_ctrl","rna_mut",
                       "P7_Math1","P7_Neurod1","P21_Neurod1",grep("^GSM",names(y),value=TRUE)),names(y))
  compare_tables(paste0("29sp_",name),x,y,c("landmark","part"),continuous,atol=1e-9,
                 thresholds=list(wb_ctrl=c(25,1000),P7_Math1=5,P7_Neurod1=5,P21_Neurod1=5))
  if (name=="public_windows") {
    ids <- fread("29_reference/tables/matlik_pairs.tsv")[stage=="P21",ip]
    predictor <- rowMeans(as.matrix(y[,..ids]))
    cuts <- quantile(predictor[y$quiet],c(.1,.9))
    a <- new("quiet_deciles.tsv.gz")
    stopifnot(all(a$high==(y$quiet & predictor>cuts[2])),all(a$low==(y$quiet & predictor<cuts[1])))
  }
}
source_table <- new("specificity_empirical.tsv")
compare_tables("29sp_component",source_table,old("specificity_empirical.tsv"),c("mark","half","track","gt"),
  c("K27_hi","K27_lo","K36_hi","K36_lo","slope","upper"),atol=1e-11,thresholds=list(slope=0,upper=0))
x <- new("all_bin_sensitivity.tsv.gz")
print(x[original_quiet!=all_quiet,.(landmark,n_read_max,all_max)])
cat("All empirical component scales and usable profile keys checked.\n")
