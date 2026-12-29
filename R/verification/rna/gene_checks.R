# Verification of the earlier overlap, gene and exposure analyses.
source("verification/rna/gst_checks.R")
source("65_gst_genes/gene_inputs.R")
audit_refs <- "verification/rna/iterations/gst/gene_audit"
old_audit <- file.path(old_genes,"results")
audit_data <- function(file,original=old_audit) read4(file,original)
refit_data <- function(file) read4(file,audit_refs)
compare_audit <- function(file,data=query_genes(file),by=NULL,reference=audit_data(file),
    tol=1e-12,signs=c("Fold","gb_log2fc","delta_pp","mc_diff","hmc_diff","rho","slope","mod_difference"),
    hits=c("q","FDR","dmr_qvalue","fisher_p","ordinary_p","Fisher_p","nearest_fdr")) {
  missing <- setdiff(names(reference),names(data))
  if (length(missing)) stop(file," missing fields ",paste(missing,collapse=", "))
  compare_sheet(as.data.frame(data)[names(reference)],reference,file,key=by,atol=tol,rtol=tol,
                signed=signs,hits=hits)
}
# Logarithmic comparison avoids an absolute tolerance near zero.
tails <- function(label,actual,expected) {
  stopifnot(identical(is.na(actual),is.na(expected)),
            all((actual==0)==(expected==0),na.rm=TRUE))
  part4(label,actual,expected,tol=1e-8,relative=TRUE,cut=.05)
}
