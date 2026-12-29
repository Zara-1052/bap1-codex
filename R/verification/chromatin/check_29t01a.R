# Independently read the original printed diagnostics from takei_preview.log.
library(data.table)
source("29_takei/spatial_inputs.R")
source("verification/chromatin/compare_tables.R")
out <- "29_takei/tables"
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
ref <- "../investigations/polycomb/results"
archive <- function(name) file.path(ref,paste0("takei_",name))
old_table <- function(name) fread(archive(name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
old_parquet <- function(name) read_parquet(file.path(study,paste0(name,".parquet")))
new_rds <- function(name) readRDS(file.path(out,paste0(name,".rds")))
new_table <- function(name) fread(file.path(out,name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
region_key <- c("cell_type","bin_id")

log <- readLines("../investigations/polycomb/logs/takei_preview.log")
probe <- fread(text=paste(grep("^chr[^ ]+ +[0-9]+ +[0-9]+$",log,value=TRUE),collapse="\n"),
               header=FALSE,col.names=c("chrom","start","stop"))
compare_tables("29t_preview_probe",new_table("probe_preview.tsv"),probe,"chrom")
rows <- log[(grep("^leiden doublet",log)+1L):(tail(grep("^rep$",log),1L)-1L)]
cluster <- 0L
records <- list()
for (line in rows) {
  fields <- strsplit(trimws(line)," +")[[1L]]
  if (length(fields)==4L) {
    cluster <- as.integer(fields[1L])
    fields <- fields[-1L]
  }
  stopifnot(length(fields)==3L)
  records[[length(records)+1L]] <- data.table(leiden=cluster,doublet=as.integer(fields[1L]),rep=1:2,
                                              n=as.numeric(fields[2:3]))
}
compare_tables("29t_preview_roster",new_table("roster_preview.tsv"),rbindlist(records)[!is.na(n)],
               c("leiden","doublet","rep"))
alignment <- new_table("table_alignment.tsv")
for (i in seq_len(nrow(alignment))) {
  a <- alignment[i]
  label <- names(ensemble)[match(a$cell_type,ensemble)]
  stopifnot(paste(label,"rows",a$median_rows,"distinct",a$distinct_labels,"alignment True") %in% log,
            a$label_order,a$same_edge_order,a$same_edge_start)
  report <- log[startsWith(log,paste(a$cell_type,a$fraction_rows,a$edge_rows,"fraction-only",a$fraction_only))]
  stopifnot(length(report)==1L,grepl(paste("median-only",a$median_only),report,fixed=TRUE))
}
bins <- new_rds("bins")
stopifnot(paste("mismatch start_x start_y",sum(alignment$start_mismatches)) %in% log,
          paste("mismatch start_x minimum",sum(bins$source_start!=bins$observed_start)) %in% log,
          paste("mismatch end maximum",sum(bins$source_end!=bins$observed_end)) %in% log,
          sum(log=="edge consistent True True")==5L)
cat("All five populations, 20 chromosomes, cell strata and coordinate diagnostics matched\n")

