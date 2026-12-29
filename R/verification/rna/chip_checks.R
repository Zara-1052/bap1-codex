# Read only the reference records corresponding to each original study.
source("verification/rna/meth_context_checks.R")
source("94_chipseeker/annotation_files.R")
proof <- "verification/rna"
study <- "../reviews/opus_audit/chipseeker"
ref <- file.path(study,"results")
secondary <- file.path(study,"verify/results")
earlier <- file.path(proof,"iterations/chipseeker")
main <- file.path(earlier,Sys.getenv("ANNOTATION_REPLAY","review"))
verifier <- file.path(earlier,Sys.getenv("VERIFIER_REPLAY","verifier"))
read_ref <- function(path,dir=ref) {
   d <- read.delim(file.path(dir,path),sep="\t",quote="",comment.char="",
        check.names=FALSE,na.strings=c("","NA","NaN","nan"),stringsAsFactors=FALSE)
   convert <- vapply(d,function(z) is.character(z) && all(is.na(z) | z %in% c("True","False")),TRUE)
   for (name in names(d)[convert]) d[[name]] <- as.logical(d[[name]])
   d
}
# Missing strings in pyarrow object arrays are represented by NULL.
read_frame <- function(path) {
   d <- read_parquet(path)
   for (name in names(d)[vapply(d,is.list,TRUE)]) {
      d[[name]] <- vapply(d[[name]],function(x) if (!length(x) || is.na(x)) NA_character_ else as.character(x),"")
   }
   d
}
check_chip <- function(label,x,y,keys=NULL,tol=1e-12,signs=c("Fold","mean_Fold","logOR")) {
   compare_sheet(as.data.frame(x)[names(y)],as.data.frame(y),label,key=keys,
                 atol=tol,rtol=tol,hits=c("FDR","p.value"),signed=signs)
}
finish_chip <- function(items,id) {
  checks <- as.data.frame(data.table::rbindlist(items,use.names=TRUE,fill=TRUE))
  write_checks(checks,file.path(proof,paste0("94c",id,".tsv")))
}
chip_arrays <- function(items,id) {
  x <- as.data.frame(data.table::rbindlist(items,use.names=TRUE,fill=TRUE))
  write_precise(x,file.path(proof,paste0("94c",id,".tsv")))
  cat(nrow(x),"checks,",sum(x$entries),"entries,",max(x$max_abs),"maximum absolute gap\n")
  if (any(!x$pass)) {print(head(x[!x$pass,],10));stop("Inspect full numerical evidence")}
}
