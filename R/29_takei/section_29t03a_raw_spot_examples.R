# 29_takei/section_29t03a_raw_spot_examples.R
# How were a nucleus and its nominal DNA locus attached to an image spot?
# Unit is a raw CSV observation preserved in one of two archive probe logs.
# Inputs are 29t01 labels, the original CSV headers and six surviving records.
# Outputs are tables/raw_examples.rds and raw_example_census.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t03a_raw_spot_examples.R

library(data.table)
source("29_takei/raw_fields.R")
out <- "29_takei/tables"
logs <- "../investigations/polycomb/logs"
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
roster <- takei_csv(file.path(study,"clustering.csv"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))

# 29t03a.1  Read the raw records retained in the probe logs ----
# These are the only single-spot observations available before selection
# and data-type conversion. The original archives have been removed.
blocks <- list()
for (label in c("first","second")) {
  lines <- readLines(file.path(logs,paste0("takei_",label,"_fields.log")))
  at <- grep("^rep,fov,cellID,",lines)
  stopifnot(length(at)==1L)
  header <- strsplit(lines[at],",",fixed=TRUE)[[1L]]
  stopifnot(!anyDuplicated(header),all(raw_columns %in% header))
  raw <- read_raw_csv(lines[at+0:3])
  cat(label,"source fields",length(header),"selected",length(raw_columns),"\n")
  print(raw[,.(rep,fov,cellID,name,chrom,n_rad_score)])
  blocks[[label]] <- convert_raw_spots(raw,roster,loci,bins)
  print(blocks[[label]]$kept[,.(rep,fov,cellID,leiden,locus_index,bin_number,n_rad_score)])
}
saveRDS(rbindlist(lapply(blocks,"[[","kept")),file.path(out,"raw_examples.rds"))
write_precise(rbindlist(lapply(blocks,"[[","census"),idcol="source"),file.path(out,"raw_example_census.tsv"))
cat("Saved six source examples in",out,"\n")

