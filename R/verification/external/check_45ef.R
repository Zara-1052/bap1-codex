# Rscript verification/external/check_45ef.R
# All exported intervals, distances, samples, maxima and repeat coverage
# values are compared exactly. A missing raw bigBed limits upstream testing.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(2L)
original <- "../investigations/acquisition/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
tables <- "45_acquisition/tables"
old <- function(name) read_tsv(file.path(original,name))
new <- function(name) read_tsv(file.path(tables,name))
ev <- list()
inputs <- new("annotations.tsv")
registered <- old("annotations.tsv")
present <- !is.na(inputs$sha256)
ev$source <- compare_tables(inputs[present, ],registered[registered$file %in% inputs$file[present],names(inputs)],
                            "UCSC","file")
manifest <- old("cage_files.tsv")
ev$samples <- compare_tables(new("cage_samples.tsv"),old("cage_samples.tsv"),"cage_samples")
ev$files <- compare_tables(new("cage_files.tsv"),manifest[1:4],"cage_files")
for (i in seq_len(nrow(manifest))) {
  path <- file.path(retained,"cage",paste0(manifest$chrom[i],".parquet"))
  stopifnot(digest::digest(file=path,algo="sha256")==manifest$hash[i])
}
for (name in c("cage","gene","transcript","refseq")) {
  x <- readRDS(file.path(tables,paste0(name,".rds")))
  y <- read_parquet(file.path(retained,paste0(name,".parquet")))
  if (name=="gene" && is.list(y$transcript_id) && !any(lengths(y$transcript_id)))
    y$transcript_id <- NA_character_
  ev[[name]] <- compare_tables(x,y,name)
}
summits <- readRDS(file.path(tables,"summit_context.rds"))
ev$peaks <- compare_tables(summits,read_parquet(file.path(original,"summit_context.parquet")),"summits")
qc <- new("annotation_qc.tsv")
reference <- old("annotation_qc.tsv")
ev$qc <- compare_tables(qc,reference[names(qc)],"annotation_qc",c("chrom","name"))
for (chr in paste0("chr",1:19)) {
  file <- file.path(retained,"tiles",paste0(chr,"_annotations.parquet"))
  stopifnot(digest::digest(file=file,algo="sha256")==reference$sha256[match(chr,reference$chrom)])
  x <- readRDS(file.path("45_acquisition/annotations",paste0(chr,".rds")))
  y <- read_parquet(file)
  ev[[chr]] <- compare_tables(x,y,chr)
}
save_comparison(do.call(rbind,ev),"verification/external/45ef.tsv")
