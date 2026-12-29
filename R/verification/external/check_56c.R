# Rscript verification/external/check_56c.R
source("verification/external/direction_arrays.R")
x <- read_tsv("56_direction/tables/common.tsv")
y <- read_tsv(file.path(direction_ref,"common.tsv"))
ev <- compare_tables(x[1:5],y[1:5],"common")
old_count <- read_tsv("../investigations/nanopore/results/age_sites.tsv")
stopifnot(sum(x$nano)==old_count$dyads)
parts <- list()
for (i in seq_len(nrow(y))) {
  chr <- y$chrom[i]
  source <- file.path(direction_cache,"selected",paste0(chr,".npz"))
  stopifnot(digest::digest(file=source,algo="sha256")==y$sha256[i])
  a <- readRDS(file.path("56_direction/selected",paste0(chr,".rds")))
  b <- read_npz(source)
  parts[[chr]] <- direction_arrays(chr,a,b)
  cat(chr,length(a$pos),"selected targets\n")
}
save_comparison(ev,"verification/external/56c.tsv")
write_arrays(parts,"56c")
