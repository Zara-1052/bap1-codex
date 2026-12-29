# Verification only. Archive readers and precision comparison functions.
source("verification/rna/meth_context_checks.R")
source("94_scale_review/scale_inputs.R")
proof <- "verification/rna"
study <- "../reviews/opus_audit/norm_literature"
validation <- file.path(study,"verify")
capture <- file.path(proof,"iterations/scale_review")
replay <- file.path(capture,Sys.getenv("SCALE_REPLAY","background"))
read_target <- function(file,root=file.path(validation,"results")) {
  read.delim(file.path(root,file),quote="",comment.char="",na.strings=c("NA",""),
             stringsAsFactors=FALSE,check.names=FALSE)
}
scale_summary <- function(items,id) {
  x <- as.data.frame(data.table::rbindlist(items,fill=TRUE))
  dest <- file.path(proof,paste0("94n",id,".tsv"))
  if ("field" %in% names(x)) return(write_checks(x,dest))
  write_precise(x,dest)
  cat(nrow(x),"components,",sum(x$entries),"entries, maximum absolute gap",max(x$max_abs),"\n")
  if (any(!x$pass)) {print(head(subset(x,!pass)));stop("Check ",dest)}
}
