# Rscript verification/chromatin/check_25pairs.R
# All paired fields, flags, accession paths and counts are exact. A fresh
# 20b table includes additional columns, so compare rows in their native
# order and check archived file hashes separately.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
scratch <- file.path(work,"scratch/opus/other_assays/fragments")
records <- "../investigations/ub_composition/other_assays/results/bam_pairs_records"
fields <- c("ch","left","span","mapq","fwd_r1")
summaries <- list()
archived <- list()
for (p in list.files(records,pattern="json$",full.names=TRUE)) {
  audit <- as.data.table(jsonlite::fromJSON(p))
  id <- sub("_recheck","",audit$sample)
  path <- file.path(scratch,paste0(audit$sample,".parquet"))
  before <- as.data.table(read_parquet(path,fields))
  current <- as.data.table(read_parquet(file.path(pairs,paste0(id,".parquet")),fields))
  stopifnot(nrow(before)==nrow(current))
  for (field in fields) {
    if (!all(before[[field]]==current[[field]])) {
      j <- which(before[[field]]!=current[[field]])[1L]
      print(rbind(before[j],current[j]))
      stop("First discrepant paired record in ",id)
    }
  }
  sample_counts <- fread(file.path("20_fragments/tables/bam_counts",paste0(id,".tsv")))
  sample_counts[,bam_bytes:=file.size(bam)]
  sample_counts[,sample:=audit$sample]
  sample_counts[,sha256:=digest::digest(file=path,algo="sha256")]
  summaries[[id]] <- sample_counts[,names(audit),with=FALSE]
  archived[[id]] <- audit
  cat(format(Sys.time()),id,nrow(current),"records, all five fields exact\n")
  rm(before,current)
  gc()
}
fresh <- rbindlist(summaries)
fwrite(fresh,"verification/chromatin/25b_paired.tsv",sep="\t")
compare_tables("25b_paired",fresh,rbindlist(archived),"sample")
cat(sum(fresh$autosomes),"pairs agree\n")
