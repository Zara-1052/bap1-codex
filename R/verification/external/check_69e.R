# Rscript verification/external/check_69e.R
# Exact control identities, shifts, states, filters and counts.
source("verification/core/compare.R")
root <- "69_strand_index/controls"
original <- "../investigations/tet_reference"
runs <- read_tsv("69_strand_index/tables/prefixes.tsv")$run
checks <- list()
for (run in runs) {
  for (tag in c("spikes","offsets")) {
    file <- paste0(run,"_",tag,".tsv")
    key <- c("sequence","strand",if (tag=="spikes") "offset" else "start")
    checks[[file]] <- compare_tables(file.path(root,file),file.path(original,"results",file),file,key)
  }
}
checks$pilot <- compare_tables(file.path(root,"probe.tsv"),file.path(original,"logs/spike_probe.tsv"),
                             "first 100k",c("sequence","strand","offset"))
keys <- readLines(file.path(root,"controls.txt"))
original_keys <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/tet_reference/controls.txt")
stopifnot(length(keys)==10L,!anyDuplicated(keys))
if (file.exists(original_keys)) {
  checks$keys <- compare_tables(data.frame(key=keys),data.frame(key=readLines(original_keys)),"QC references")
}
save_comparison(do.call(rbind,checks),"verification/external/69e.tsv")
