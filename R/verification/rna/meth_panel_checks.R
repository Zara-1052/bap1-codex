# Reference readers and comparison limits for 65p, verification only.
source("verification/rna/meth_context_checks.R")
source("65_methylation_panels/panel_inputs.R")
source5 <- "../reviews/opus_audit/meth_result5"
issued5 <- file.path(source5,"results")
second5 <- file.path(source5,"verify/results")
replay5 <- Sys.getenv("METH5_REPLAY","verification/rna/iterations/65_panels/source")
capture5 <- Sys.getenv("METH5_CAPTURE","verification/rna/iterations/65_panels/reviews")
proof5 <- Sys.getenv("METH5_PROOF","verification/rna")
dir.create(proof5,showWarnings=FALSE,recursive=TRUE)
ref5 <- function(stem) read_parquet(file.path(capture5,paste0(stem,".tsv.parquet")))
read5 <- function(stem) read_panel_file(paste0(stem,".tsv"))
finish5 <- function(checks,label) {
  records <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE,fill=TRUE))
  write_checks(records,file.path(proof5,paste0("65p",label,".tsv")))
}
arrays5 <- function(checks,label) {
  records <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE,fill=TRUE))
  write_precise(records,file.path(proof5,paste0("65p",label,".tsv")))
  cat(nrow(records),"array checks,",sum(records$entries),"values, largest difference",max(records$max_abs),"\n")
  if (any(!records$pass)) {
    print(head(records[!records$pass,],12))
    stop("Inspect 65p",label,".tsv")
  }
}
check5 <- function(stem,observed=read5(stem),keys=NULL,original=issued5,digits=6L,
                   atol=1e-12,rtol=1e-12,signed=character(),fixed=FALSE) {
  ref <- ref5(stem)
  disp <- read4(paste0(stem,".tsv"),original)
  observed <- observed[names(ref)]
  before <- compare_sheet(observed,ref,paste(stem,"full"),keys,atol=atol,rtol=rtol,signed=signed)
  numbers <- names(observed)[vapply(observed,is.double,TRUE)]
  shown <- if (fixed) {
    for (field in numbers) observed[[field]] <- round(observed[[field]],digits)
    observed
  } else print_fields(observed,digits)
  after <- compare_sheet(shown,disp,paste(stem,"printed"),keys,atol=0,rtol=0,signed=signed)
  rbind(before,after)
}
