# 65_gst_runs/input_tables.R
# These are six different GST region tables, several using the same
# libraries. The three normalized-count exports are in genomic order.
# The results tables are in FDR order. Always join by the entire peak.
source("shared/formats.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
repositories <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
assay_root <- file.path(repositories,"mariner_hi-c")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
drive <- Sys.getenv("LAB_2","/data2/rs_256")
dpa <- file.path(drive,"workdir/DPA/MeCP2")
bw_dir <- Sys.getenv("GST_BW","/media/rs_256/normalization")
lab_tables <- file.path(assay_root,"biomodal/downstream/plots/visualizations/tables")
run_tables <- Sys.getenv("GST_RUNS","65_gst_runs/tables")
scale_tables <- Sys.getenv("GST_SCALE","65_gst_scale/tables")
young_tables <- Sys.getenv("GST_YOUNG","65_gst_young/tables")
gene_tables <- Sys.getenv("GST_GENES","65_gst_genes/tables")
local_tables <- Sys.getenv("GST_EXPOSURE","65_gst_exposure/tables")
workers <- as.integer(Sys.getenv("GST_WORKERS","1"))
autosomes <- paste0("chr",1:19)
key <- c("seqnames","start","end")
threshold <- .05
releases <- c(aug="260806_MeCP2_adult_filtered_final",agectrl="MeCP2_ctrl_adultvsyoung",
              agemut="MeCP2_mut_adultvsyoung",p13="MeCP2_P13",p12="MeCP2_P12_260528")
table_file <- function(version,counts=FALSE) {
  if (version=="feb") {
    stopifnot(!counts)
    return(file.path(assay_root,"peaks/mecp2/MeCP2_annotated.txt"))
  }
  folder <- releases[[version]]
  stem <- if (version=="p13") paste0(folder,"_diffbind") else folder
  suffix <- if (counts) "_normalized_counts.csv" else "_diffbind_results.txt"
  file.path(dpa,folder,paste0(stem,suffix))
}
peak_key <- function(d) sprintf("%s:%.0f-%.0f",d$seqnames,d$start,d$end)
read_results <- function(version,fields=NULL) {
  d <- data.table::fread(table_file(version),sep="\t",header=TRUE,quote="",select=fields,
                         check.names=FALSE,na.strings=c("","NA"),data.table=FALSE)
  stopifnot(!anyDuplicated(d[key]))
  if ("width" %in% names(d)) stopifnot(all(d$end-d$start+1L==d$width))
  d
}
read_normalized <- function(version) {
  d <- data.table::fread(table_file(version,TRUE),sep=",",header=TRUE,check.names=FALSE,data.table=FALSE)
  stopifnot(all(d[[1L]]==seq_len(nrow(d))))
  d <- d[-1L]
  stopifnot(!anyDuplicated(d[key]),all(d$width==d$end-d$start+1L))
  d
}
read_gst <- function(file,dir=run_tables) {
  path <- file.path(dir,file)
  if(endsWith(path,".rds")) return(readRDS(path))
  read.delim(path,comment.char="",na.strings=c("NA",""),check.names=FALSE)
}
gst_libraries <- function() {
  lib <- read_gst("libraries.tsv")
  lib$batch <- as.character(lib$batch)
  lib
}
