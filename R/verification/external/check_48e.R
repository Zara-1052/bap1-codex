# Rscript verification/external/check_48e.R
# Block keys, observed and missing positions and sample order must match
# exactly. Allow 1e-10 points for summing site fractions in disjoint pieces.
source("shared/formats.R")
source("shared/geo_records.R")
source("verification/core/compare.R")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
label <- Sys.getenv("BAP1_BLOCK_CHECK","48e")
check_hashes <- identical(label,"48e")
old <- "../investigations/inside_genes/results"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/inside_genes")
manifest <- read_tsv(file.path(old,"coverage_files.tsv"))
receipts <- read_tsv(file.path(out,"files.tsv"))
data.table::setDTthreads(1L)
checks <- list()
if (check_hashes) checks$source <- compare_tables(file.path(out,"polycomb_reference.tsv"),
                         file.path(old,"polycomb_reference.tsv"),"initial_inputs")
checks$qc <- compare_tables(file.path(out,"support.tsv"),file.path(old,"support.tsv"),"counts",c("chrom","mode"))
dna <- readRDS(file.path(out,"dna.rds"))
fields <- grep("^([TMH][0-9]|GSM)",names(dna),value=TRUE)
stopifnot(length(fields)==68L)
checks$all <- compare_tables(dna,read_parquet(file.path(old,"dna.parquet")),"primary",NULL,fields,1e-10)
for (j in seq_len(nrow(manifest))) {
  chr <- manifest$chrom[j]
  frozen <- file.path(work,paste0(chr,".parquet"))
  file <- file.path(out,paste0(chr,".rds"))
  stopifnot(file_sha(frozen)==manifest$sha256[j],file.size(frozen)==manifest$bytes[j],
            receipts$chrom[j]==chr,file_sha(file)==receipts$sha256[j])
  stored <- read_parquet(frozen)
  candidate <- readRDS(file)
  checks[[chr]] <- compare_tables(candidate,stored,chr,c("block","mode"),fields,1e-10)
  positions <- readRDS(file.path(out,"sites",paste0(chr,".rds")))
  earlier <- read_parquet(file.path("verification/external/48e_replay",paste0(chr,".parquet")))
  loc <- paste(chr,"positions")
  checks[[loc]] <- compare_tables(positions[names(earlier)],earlier,loc)
  cat(chr,nrow(earlier),"positions,",nrow(stored),"block by support rows\n")
}
save_comparison(do.call(rbind,checks),paste0("verification/external/",label,".tsv"))
