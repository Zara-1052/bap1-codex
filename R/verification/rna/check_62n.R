# From research/R in mariner_env   Rscript verification/rna/check_62n.R
source("verification/rna/mixture_tables.R")
grid <- readRDS("60_composition/tables/atlas_grid.rds")
file <- file.path(work,"retained/atlas/dyads/coordinates.npz")
logged <- readLines("../reviews/mixture_critique/logs/offsets.log")
stopifnot(any(grepl(sha(file),logged,fixed=TRUE)))
reference <- read_npz(file,"all_cg")$all_cg
stopifnot(length(reference)==20383623L,all(reference==grid$reference))
checks <- list()
for (kind in c("offset","pair","overlap")) for (suffix in c("_chrom.tsv",".tsv")) {
  name <- paste0("geo_",kind,suffix)
  # In this specific table total is the sum of percent values,
  # with twelve significant digits. Apply the published 12-digit arithmetic
  # rule to it, keeping all integer coordinates and counts exact.
  counts <- c("n","covered","positive","zero","offset","h_offset","m_offset","h_position",
    "shift","n_h","n_m","n_both","h_only","h_positive_pair","both_positive","excess",
    "exact100","m_neither","m_same_only","m_opposite_only","m_both")
  checks[[name]] <- check62(name,exact=counts)
}
write_checks(do.call(rbind,checks),"verification/rna/62n.tsv")
