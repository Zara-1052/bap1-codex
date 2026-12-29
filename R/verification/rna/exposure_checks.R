# Verification readers for 65ge01 onward. All analyses use a separate
# regenerated branch. The original review data are comparison inputs here.
source("verification/rna/gene_checks.R")
source("65_gst_exposure/local_inputs.R")
capture <- "verification/rna/iterations/gst/eligibility"
original_check <- function(file,folder=old_final) read4(file,folder)
initial_check <- function(file) read4(file,file.path(capture,"initial"))
updated_check <- function(file) read4(file,file.path(capture,"updated"))
coordinates <- file.path(old_final,"coordinates")
# Match table-specific digits in historical exports. Preserve raw
# intermediate arithmetic separately through the in-memory replay.
compare_local <- function(file,x=read_local(file),y=original_check(file),
      keys=NULL,tol=1e-12,signs=c("mc_delta","hmc_delta","modc_delta","gap_pp","contrast"),
      hits=c("mc_q","hmc_q","p_value","p_adj")) {
  compare_audit(file,x,keys,y,tol=tol,signs=signs,hits=hits)
}
