# 94_scale_review/scale_inputs.R
# The original question concerns the log2 mutant/control ratio of
# total sequenced fragments per genome. Keep age and assay fixed.
source("shared/precision.R")
data.table::setDTthreads(1L)
project <- Sys.getenv("BAP1_SCALE_REVIEW","94_scale_review")
tables <- file.path(project,"tables")
figures <- file.path(project,"figures")
historic <- file.path(project,"historical")
for (folder in c(tables,figures,historic)) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
public <- "20_fragments/tables"
ub <- "22_ubiquitin/tables"
normalization <- "24_normalization/tables"
alternate <- "92_provenance/tables/overlay"
chromosomes <- paste0("chr",1:19)
widths <- c(15000L,10000L)
label_width <- 50L
assay <- "H2AK119ubLate"
read_scale <- function(file,folder=tables) read.delim(file.path(folder,file),sep="\t",check.names=FALSE,
                               na.strings=c("NA",""),stringsAsFactors=FALSE,comment.char="")
save_scale <- function(x,file,folder=tables) write_precise(x,file.path(folder,file))
