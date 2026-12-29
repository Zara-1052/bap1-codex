# Rscript verification/external/check_78abc.R
# Exact ID order, processed f32 measurements, selection flags,
# raw unsigned intensities, sample and chip identities. The ordered
# alternate table is constructed directly from the retained files
# by replay_78.py without using any R results for selection.
source("verification/core/compare.R")
source("78_cortical_tet/array_inputs.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/78"
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
result <- list()
beta <- readRDS(file.path(array_tables,"betas.rds"))
ref <- read_parquet(file.path(replay,"betas.parquet"))
result$all <- compare_tables(beta,ref,"all processed calls")
rm(beta,ref)
invisible(gc())
selected <- read_tsv(file.path(array_tables,"probe_selection.tsv.gz"))
reference <- read_parquet(file.path(replay,"selection.parquet"))
d <- selected[names(reference)]
for (key in setdiff(names(d),"Probe_ID")) d[[key]] <- ifelse(is.na(d[[key]]),-1L,as.integer(d[[key]]))
result$selected <- compare_tables(d,reference,"eligibility flags")
filtered <- readRDS(file.path(array_tables,"filtered_probes.rds"))
ref <- read_parquet(file.path(archive,"mm285_filtered.parquet"))
result$mapped <- compare_tables(filtered[filtered$historical,names(ref)],ref,"before lab filter")
rm(ref,filtered)
invisible(gc())
for (version in c("historical","documented")) {
  ref <- if (version=="historical") read_parquet(file.path(archive,"mm285.parquet")) else
                           read_parquet(file.path(replay,"documented.parquet"))
  result[[version]] <- compare_tables(array_probes(version),ref,paste(version,"lab probes"))
}
intensities <- readRDS(file.path(array_tables,"intensities.rds"))
ref <- read_parquet(file.path(replay,"idat.parquet"))
stopifnot(identical(colnames(intensities),names(ref)))
result$raw <- compare_tables(as.data.frame(intensities),ref,"IDAT intensities")
meta <- read_tsv(file.path(array_tables,"scanner_design.tsv"))
result$chip <- compare_tables(meta,read_tsv(file.path(old,"array_design.tsv"))[names(meta)],"physical assignments")
save_comparison(do.call(rbind,result),"verification/external/78abc.tsv")
