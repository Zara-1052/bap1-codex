# Rscript verification/external/check_79ab.R
# The saved 45ae percentages are the exact binary float32 values.
# Recomputed sequence scores allow 1e-12 for orientation reductions.
# The archival text carried 16 digits. All weight columns except the
# repeated mean use exactly the same order. Mean tolerance 5e-18.
source("verification/core/compare.R")
source("79_same_sites/linked_sites.R")
old <- "../verification"
replay <- "verification/external/iterations/79/regions"
sha <- function(f) digest::digest(file=f,algo="sha256")
tests <- list()
labels <- read_tsv(file.path(same_tables,"score_differences.tsv.gz"))
original <- read_tsv(file.path(old,"score_differences.tsv.gz"))
tests$words <- compare_tables(labels,original,"scores",NULL,names(original)[-1L],1e-12)
tests$dna <- compare_tables(same_dna(),read_parquet(file.path(old,"window_dna.parquet")),"windows")
x <- read_tsv(file.path(same_bed,"windows.tsv.gz"))
a <- read_tsv(file.path(same_bed,"assignments.tsv"))
cp <- read_tsv(file.path(same_bed,"CpGs.tsv.gz"))
map <- readRDS(file.path(same_tables,"matched.rds"))
for (folder in c(same_bed,file.path(old,"regions"),replay)) {
  manifest <- strsplit(readLines(file.path(folder,"SHA256SUMS")),"  ",fixed=TRUE)
  for (row in manifest) stopifnot(sha(file.path(folder,row[2]))==row[1])
}
for (name in c("KR.bed","Ac.bed","assignments.tsv")) {
  hashes <- vapply(file.path(c(same_bed,file.path(old,"regions"),replay),name),sha,"")
  stopifnot(length(unique(hashes))==1L)
  cat(name,hashes[1],"identical\n")
}
stopifnot(length(unique(x$site))==nrow(x),!anyDuplicated(cp[c("chrom","pos0")]),
  identical(cp$panel_index,map$CpGs$panel_index),all(cp$pos0+1L==cp$end0))
for (folder in c(file.path(old,"regions"),replay)) {
  ref <- read_tsv(file.path(folder,"windows.tsv.gz"))
  sites <- read_tsv(file.path(folder,"CpGs.tsv.gz"))
  k <- basename(dirname(folder))
  tests[[paste(k,"windows")]] <- compare_tables(x,ref,paste(k,"windows"),NULL,"mean_weight",5e-18)
  tests[[paste(k,"CpGs")]] <- compare_tables(cp,sites,paste(k,"CpGs"),NULL,same_scores,1e-12)
  for (col in a$column) stopifnot(all((x[[col]]>0)==(ref[[col]]>0)))
  stopifnot(all((abs(cp$A)>=2)==(abs(sites$A)>=2)),all(sign(cp$A)==sign(sites$A)))
}
# Confirm the site row references independent of the text alignment.
panel <- read_parquet("../investigations/direction/results/em_panel.parquet")
i <- cp$panel_index+1L
stopifnot(all(cp$pos0==panel$pos0[i]),all(cp$chrom==panel$chrom[i]),
          all(x$start[match(cp$window,x$window)]==panel$start[i]))
save_comparison(do.call(rbind,tests),"verification/external/79ab.tsv")
