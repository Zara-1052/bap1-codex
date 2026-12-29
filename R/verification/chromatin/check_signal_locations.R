# Verify the current input path in sections originally reading the
# retired 50 bp files. Keep the independent element check from 02b.
library(data.table)
source("shared/formats.R")
setDTthreads(1L)
files <- c("21_variant/section_21a_identity.R","21_variant/section_21b_arms.R",
           "21_variant/section_21h_grid.R","24_scale/section_24a_depth.R",
           "24_scale/section_24e2_bin_signals.R","24_scale/section_24l_identity_tests.R",
           "28_redteam/section_28r01_percentile_populations.R")
root <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
for (path in files) {
  code <- parse(path)
  lines <- grep('^(bins|signals) <- Sys.getenv\\("BAP1_BINS"',readLines(path),value=TRUE)
  stopifnot(length(lines)==1L,identical(eval(parse(text=lines)),root))
  cat(path,":",lines,"\n")
}
proof <- fread("verification/core/signal_bins.tsv")
stopifnot(nrow(proof)==194L*19L,all(proof$changed==0L & proof$max_difference==0))
paths <- file.path(root,paste0(unique(proof$track),".h5"))
stopifnot(all(file.exists(paths)))
for (key in c("adult_ub_ctrl_all_1","adult_z_ctrl_all_1")) {
  data <- read_h5(file.path(root,paste0(key,".h5")),"chr19")
  stopifnot(length(data)==proof[chrom=="chr19" & track==key,n_bins])
}
cat(length(paths),"tracks,",sum(proof$n_bins),"previously verified 50 bp bins\n")
