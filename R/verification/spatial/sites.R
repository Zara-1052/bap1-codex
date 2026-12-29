# Rscript verification/spatial/sites.R
source("verification/core/compare.R")
source("40_spatial/center_and_flanks.R")
root <- file.path(Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained"), "spatial")
reports <- list()
# Peak parser was checked separately in chapter 03. Retain its small
# discrepancies but require identical selections, indices and positions.
for (assay in assays) {
  a <- readRDS(file.path("40_spatial/panels", paste0(assay, "_metadata.rds")))
  b <- read_parquet(file.path(root, paste0(assay,".parquet")))
  reports[[assay]] <- compare_tables(a,b,assay, numeric_fields = c("Fold","FDR","Conc_ctrl","Conc_mut"),
                                    atol = 1e-16, rtol = 8e-15)
  values <- readRDS(file.path("40_spatial/panels", paste0(assay, "_percent.rds")))
  old <- read_npz(file.path(root,paste0(assay, ".npz")))
  stopifnot(all(a$row == old$row), all(as.matrix(a[c("n_core","n_inner","n_flank")]) == old$n))
  for (j in 1:3) for (k in 1:2) {
    observed <- float32(values[[j]][[k]])
    expected <- old$pp[,j,,k]
    stopifnot(identical(is.na(unname(observed)), is.na(unname(expected))),
              all(observed == expected, na.rm = TRUE))
    cat(assay, j, k, length(expected), "cells match at stored precision\n")
  }
}
save_comparison(do.call(rbind,reports), "verification/spatial/panels.tsv")
compare_sites <- function(chr) {
  source <- read_parquet(file.path(root,"sites",paste0("atac_",chr,".parquet")))
  x <- atac_sites(chr)
  x$fractions[is.na(x$fractions)] <- -1L
  fresh <- data.frame(x$key[1:5], x$fractions, x$pilot, check.names = FALSE)
  stopifnot(identical(names(source),names(fresh)), nrow(source) == nrow(fresh))
  for (field in names(source)) {
    if (!all(source[[field]] == fresh[[field]])) {
      i <- which(source[[field]] != fresh[[field]])[1]
      stop(chr, " ", field, " ", i, " ", fresh$pos[i])
    }
  }
  cat(chr, nrow(fresh), "occurrences\n")
  data.frame(chrom = chr, rows = nrow(fresh), fields = ncol(fresh),
             observations = sum(fresh$complete), changed = 0L)
}
results <- parallel::mclapply(chromosomes, compare_sites, mc.cores = 2L)
stopifnot(all(vapply(results,is.data.frame,TRUE)))
data.table::fwrite(do.call(rbind,results),"verification/spatial/occurrences.tsv",sep = "\t")
