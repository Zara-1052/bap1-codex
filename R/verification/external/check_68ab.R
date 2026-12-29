# Rscript verification/external/check_68ab.R
# Exact files, sample identities, bit masks, positions, orientation,
# chain-boundary samples and random draw identities. All are discrete.
source("verification/core/compare.R")
source("68_nanopore/nano_inputs.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
archive <- "../investigations/nanopore/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
ev <- list()
for (file in c("samples.tsv","downloads.tsv","mm39.tsv","mapping.tsv","mapping_check.tsv.gz")) {
  original <- read_tsv(file.path(archive,file))
  fresh <- read_tsv(file.path(nano_tables,file))
  grid <- file %in% c("mm39.tsv","mapping.tsv")
  fields <- if (grid) setdiff(names(original),c("sha256","bytes")) else names(original)
  ev[[file]] <- compare_tables(fresh[fields],original[fields],file)
  if (!grid) next
  is_ref <- file=="mm39.tsv"
  for (i in seq_len(nrow(original))) {
    chr <- original$chrom[i]
    location <- if (is_ref) "scratch/nanopore/reference" else "retained/nanopore/map"
    path <- file.path(work,location,paste0(chr,".npz"))
    if (!file.exists(path)) stop(path," missing")
    stopifnot(file.size(path)==original$bytes[i],digest::digest(file=path,algo="sha256")==original$sha256[i])
    x <- if (is_ref) read_mm39(chr) else read_nano_map(chr)
    y <- read_npz(path)
    key <- paste(file,chr)
    ev[[key]] <- compare_tables(as.data.frame(x),as.data.frame(y),key)
  }
  cat(file,nrow(original),"chromosomes and contigs checked\n")
}
save_comparison(do.call(rbind,ev),"verification/external/68ab.tsv")
