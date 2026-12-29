# 22_ubiquitin/paired_pc1.R
# The original study read an exported contact table. Use the 33a
# reconstruction by default. To isolate the supplied-input comparison
# on EC2 set BAP1_QUIET_PC1=retained before starting the section.
paired_compartments <- function(fields,source_table=Sys.getenv("BAP1_QUIET_PC1","connected")) {
  if (source_table=="connected") {
    path <- "33_compartments/tables/pc1_bins.rds"
    pc <- data.table::as.data.table(readRDS(path))[,..fields]
  } else if (source_table=="retained") {
    path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/contacts/pc1_bins.parquet")
    source("shared/formats.R")
    pc <- data.table::as.data.table(read_parquet(path,fields))
  } else stop("Choose connected or retained for BAP1_QUIET_PC1")
  key <- c("chrom","start")
  if (anyDuplicated(pc,by=key)) {
    print(pc[duplicated(pc,by=key)][1L])
    stop("Duplicate 25 kb start")
  }
  cat("Paired reference from",path,"with",nrow(pc),"bins\n")
  pc
}
