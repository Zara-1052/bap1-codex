# 29_reference/chip_sources.R
# Keep public accession, assembly, antibody, fraction and stage
# explicit. All local files are read in place.
source("29_coding/gene_regions.R")
source("shared/measurements.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
public_root <- "29_reference/tables"
raw_source <- Sys.getenv("BAP1_PUBLIC_CHIP",file.path(study,"laas_bw"))
source_dir <- file.path(study,"ramesh")
chip_archive <- file.path(study,"matlik")
series_dir <- file.path(study,"specificity")
lengths_mm10 <- fread("04_reference/tables/sequence.tsv",select=c("chrom","length"))
bp <- setNames(lengths_mm10$length,lengths_mm10$chrom)
# Return complete sample sections, retaining repeated annotations.
geo_samples <- function(path) {
  lines <- readLines(path,warn=FALSE)
  labels <- startsWith(lines,"^SAMPLE = ")
  records <- split(lines,cumsum(labels))
  records[names(records)!="0"]
}
field <- function(entry,tag) {
  prefix <- paste0("!Sample_",tag," = ")
  x <- entry[startsWith(entry,prefix)]
  if (length(x)!=1L) stop(entry[1L]," expected exactly one ",tag)
  substring(x,nchar(prefix)+1L)
}
# Read the rebuilt profile if its original BigWig was present. Use
# the exact retained archive for a missing source; never a different GSM.
chip_tiles <- function(gsm,chr,rebuilt) {
  if (gsm %in% rebuilt) {
    return(readRDS(file.path(public_root,"tiles",paste0(gsm,"_",chr,".rds"))))
  }
  read_npz(file.path(chip_archive,paste0(gsm,".npz")),chr)[[1L]]
}
