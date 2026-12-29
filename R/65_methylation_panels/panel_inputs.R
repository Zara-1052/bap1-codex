# 65_methylation_panels/panel_inputs.R
# Adult mm10 panels. The run-5 dates, BED and regional extract paths,
# and pool identities come from the six-context comparison in 65m01.
source("65_methylation_context/context_inputs.R")
panel_dir <- Sys.getenv("METH5_TABLES","65_methylation_panels/tables")
plot_dir <- Sys.getenv("METH5_FIGURES","65_methylation_panels/figures")
lab_tables <- file.path(dirname(modality),"plots/visualizations/tables")
chip_dir <- file.path(repos,"mariner_hi-c/peaks")
assay_tables <- Sys.getenv("METH5_GST","66_noncg/tables")
count_data <- "07_regional_counts/historical/adult_genes_records.tsv.gz"
model_data <- "08_pool_models/historical/genes_sex_batch_models.tsv.gz"
alpha <- .05
pair_ids <- c("F","M","F-B2","M-B2")
mouse_autosomes <- paste0("chr",1:19)
state_order <- c("Active_Promoter","Repressed_Promoter","Bivalent_Promoter",
                 "Polycomb","Active_Enhancer","Poised_Enhancer","Unmarked")
polycomb <- c("Repressed_Promoter","Polycomb","Bivalent_Promoter")
mark_name <- c(mc="5mC",hmc="5hmC",modc="Total modified C")
read_panel_file <- function(file) {
  path <- file.path(panel_dir,file)
  if (endsWith(file,".rds")) readRDS(path) else
    read.delim(path,check.names=FALSE,comment.char="",na.strings=c("NA",""))
}
# 66q1 stores every original row in the order used to resolve ties.
gst_input <- function() {
  x <- readRDS(file.path(assay_tables,"legacy56/dmr_assignments.rds"))$peaks
  stopifnot(identical(x$input_row,seq_len(nrow(x))))
  as.data.frame(x)
}
