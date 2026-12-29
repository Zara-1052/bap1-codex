# Verification only. Keep archive readers and laboratory comparisons
# separate from the numbered calculations and from alternate analyses.
source("verification/rna/meth_context_checks.R")
source("65_gst_runs/input_tables.R")
old_runs <- "../reviews/opus_audit/gst_runs"
old_scale <- "../reviews/opus_audit/gst_scale"
old_young <- "../reviews/opus_audit/gst_young"
old_genes <- "../reviews/audit_methylation"
old_final <- "../reviews/final"
old_gst <- "../reviews/gst"
gst_checks <- Sys.getenv("GST_PROOF","verification/rna")
gst_replay <- Sys.getenv("GST_REFERENCE","verification/rna/iterations/gst/original")
dir.create(gst_checks,showWarnings=FALSE,recursive=TRUE)
ref_gst <- function(dir,name,verify=FALSE) {
  location <- if (verify) file.path(dir,"verify/results") else file.path(dir,"results")
  read4(name,location)
}
check_gst <- function(dir,file,d,keys=NULL,verify=FALSE,tol=1e-12,signs=c("Fold","log2FC","beta","LFC","effect"),
                      hits=c("q","FDR","padj"),suffix="") {
  reference <- ref_gst(dir,file,verify)
  absent <- setdiff(names(reference),names(d))
  if (length(absent)) stop(file," missing ",paste(absent,collapse=", "))
  compare_sheet(as.data.frame(d)[names(reference)],reference,paste0(file,suffix),keys,
                atol=tol,rtol=tol,signed=signs,hits=hits)
}
finish_gst <- function(checks,id) {
  x <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE,fill=TRUE))
  write_checks(x,file.path(gst_checks,paste0("65g",id,".tsv")))
}
finish_arrays <- function(checks,id) {
  x <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE,fill=TRUE))
  write_precise(x,file.path(gst_checks,paste0("65g",id,".tsv")))
  cat(nrow(x),"field comparisons,",sum(x$entries),"entries, max discrepancy",max(x$max_abs),"\n")
  if (any(!x$pass)) {print(head(x[!x$pass,],14));stop("Array differences in ",id)}
}
integer_hash <- function(x) {
  stopifnot(all(x==as.integer(x)))
  digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
}
