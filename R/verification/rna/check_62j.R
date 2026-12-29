# From research/R in mariner_env   Rscript verification/rna/check_62j.R
source("verification/rna/mixture_tables.R")
files <- c("ena_bisulfite.tsv","ena_other.tsv","laas_tracks.tsv","laas_runs.tsv","methbase_tracks.tsv")
checks <- lapply(files,check62)
query <- read62("ena_queries.tsv")
url <- grep("^https://",readLines("../reviews/mixture_critique/logs/ena.log"),value=TRUE)
stopifnot(length(url)==2L)
checks$queries <- check62("ENA search",query["url"],data.frame(url=url))
record <- grep("^GSM9705[0-9]+ +",readLines("../reviews/mixture_critique/logs/download.log"),value=TRUE)
printed <- read.table(text=record,col.names=c("sample","run_accession","base_count","read_count","fastq_bytes",
                                              "sra_bytes"),na.strings="NaN")
usage <- read62("laas_runs.tsv")
checks$metadata <- check62("printed run metadata",usage[names(printed)],printed,key="run_accession")
write_checks(do.call(rbind,checks),"verification/rna/62j.tsv")
