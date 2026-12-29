# 56_strand_audit/audit_inputs.R
# A fresh read of the pilot files, with each control immediately
# followed by its matched mutant. All internal genomic keys are the
# zero-based plus C or its adjacent base, both in mm10 coordinates.
source("53_sequence/window_groups.R")
source("45_acquisition/genomic_intervals.R")
donors <- c("ctrl_3139","mut_3391","ctrl_3200","mut_3201")
bismark <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                  "mariner_hi-c/biomodal/qc-compare/wgbs/bismark")
strand_tables <- "56_strand_audit/tables"
strand_history <- "56_strand_audit/historical"
source_record <- function(sample,chr) file.path("56_strand_audit/raw",sample,paste0(chr,".rds"))
panel_file <- function(chr) file.path("56_strand_audit/panels",paste0(chr,".rds"))
read_strands <- function(chr) readRDS(panel_file(chr))
file_sha <- function(path) digest::digest(file=path,algo="sha256")
read_methylation_report <- function() {
  x <- read.delim(file.path(bismark,"summary/bismark_summary_report.txt"),check.names=FALSE)
  id <- vapply(donors,function(mouse) {
    j <- which(grepl(mouse,x$File,fixed=TRUE))
    if (length(j)!=1) stop("Check report entries for ",mouse)
    j
  },1L)
  data.frame(sample=donors,x[id,],row.names=NULL,check.names=FALSE)
}
