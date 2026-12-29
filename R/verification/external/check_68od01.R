# Rscript verification/external/check_68od01.R
# Every extra base, reference direction and mask bit is discrete.
source("verification/external/nano_compare.R")
source("68_sites/linked_counts.R")
path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/nanopore/outer.npz")
manifest <- read_tsv(file.path(nano_reference,"extended_file.tsv"))
stopifnot(digest::digest(file=path,algo="sha256")==manifest$sha256)
old <- read_npz(path)
current <- readRDS("68_odds/tables/outer.rds")
ev <- list(compare_nano("68_odds/tables","extended.tsv","chrom"))
for (key in names(old)) {
  ev[[key]] <- compare_tables(data.frame(value=current[[key]]),data.frame(value=old[[key]]),key)
}
save_comparison(dplyr::bind_rows(ev),"verification/external/68od01.tsv")
