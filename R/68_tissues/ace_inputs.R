# 68_tissues/ace_inputs.R
# ACE-seq reports nonconversion and depth, not a simultaneous 5mCG
# measurement. Keep the published aggregate series separate from runs.
source("68_amount/split_contrasts.R")
tissue_tables <- "68_tissues/tables"
ace_names <- c("TetTKO.ESC","WT.ESC","WT.Neuron")
ace_fields <- c("nonconverted","coverage")
ace_file <- function(id) paste0("GSE116016_ACE-Seq_",id,".mm9_CG.txt.gz")
ace_path <- function(chr,id) file.path("68_tissues/ace",id,paste0(chr,".rds"))
ace_counts <- function(chr,id) {
  v <- readRDS(ace_path(chr,id))
  stopifnot(v$source==id,identical(dimnames(v$counts)[[3]],ace_fields))
  v$counts
}
