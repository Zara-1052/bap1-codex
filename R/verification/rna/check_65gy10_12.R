# From research/R in mariner_env   Rscript verification/rna/check_65gy10_12.R
source("verification/rna/gst_checks.R")
source("65_gst_runs/fragment_sets.R")
checks <- arrays <- list()
lib <- read_gst("library_qc.tsv",young_tables)
lib$h5 <- file.path(work,"retained/noncg/fragments",basename(lib$h5))
lib$aut_frag_all <- lib$frag_all
lib$aut_frag_q15 <- lib$frag_q15
lib$aut_frag_q30u <- lib$frag_q30u
checks$qc <- check_gst(old_young,"library_qc.tsv",lib,"track")
checks$core <- check_gst(old_young,"bap1_retention.tsv",read_gst("bap1_retention.tsv",young_tables),
                      c("track","reference"),tol=1e-10)
checks$read <- check_gst(old_young,"bap1_retention_verify.tsv",read_gst("first_read_retention.tsv",young_tables),
                      "bam",TRUE)
summary <- read_gst("summary_calls.tsv",young_tables)
reference <- ref_gst(old_young,"summary_calls.tsv")
reference$secs <- NULL
checks$summary <- compare_sheet(summary,reference,"summary_calls",c("set","design","method"),atol=1e-8,rtol=1e-8)
checks$run <- check_gst(old_young,"run_term.tsv",read_gst("run_term.tsv",young_tables),"item",tol=1e-10)
# Signs in a singular decomposition are arbitrary. Compare the
# stimulus correlation after rotating each PC by the same sign.
points <- read_gst("pca_scores.tsv",young_tables)
variance <- read_gst("pca_variance.tsv",young_tables)
prior <- ref_gst(old_young,"pca_scores.tsv")
saved <- read_gst("pca_inputs.rds",young_tables)
labels <- list()
np <- reticulate::import("numpy",convert=FALSE)
pd <- reticulate::import("pandas",convert=FALSE)
stopifnot(identical(points$track,prior$track),identical(points$libs,prior$libs))
for (id in names(saved)) {
  names <- strsplit(id," ",fixed=TRUE)[[1]]
  use <- points$set==names[1] & points$libs==names[2]
  stat <- variance$set==names[1] & variance$libs==names[2]
  fit <- saved[[id]]
  rows <- match(points$track[use],lib$track)
  x <- gst_counts(names[1],"q15")[,rows,drop=FALSE]
  regions <- ref_gst(old_young,paste0("regions_",names[1],".tsv.gz"))
  # Recover the missing variance-ordered list exactly as in pca.py.
  python <- reticulate::py
  python$x <- x
  python$depth <- lib$frag_q15[rows]
  reticulate::py_run_string("
import numpy as np, pandas as pd
X = pd.DataFrame(x.astype(float))
cpm = np.log2((X+1) / np.asarray(depth) * 1e6)
cpm = cpm.loc[X.sum(axis=1) >= 10*X.shape[1]]
top = cpm.loc[cpm.var(axis=1).sort_values(ascending=False).index[:5000]]
centered = top.sub(top.mean(axis=1), axis=0).T.values
")
  chosen <- regions$rid[as.integer(reticulate::py_eval("top.index.values"))+1L]
  arrays[[id]] <- part4(paste(id,"PCA region order"),fit$selected,chosen)
  arrays[[paste(id,"matrix")]] <- part4(paste(id,"centered matrix"),fit$matrix,python$centered,1e-12)
  for (pc in paste0("PC",1:3)) {
    alignment <- sign(sum(points[[pc]][use]*prior[[pc]][use]))
    points[[pc]][use] <- alignment*points[[pc]][use]
    v <- stat & variance$pc==paste0("r_genotype_",pc)
    variance$var_explained[v] <- alignment*variance$var_explained[v]
    labels[[paste(id,pc)]] <- data.frame(id,pc,alignment)
  }
}
write_precise(do.call(rbind,labels),file.path(gst_checks,"65gy11_orientation.tsv"))
checks$pca <- check_gst(old_young,"pca_scores.tsv",points,c("set","libs","track"),tol=1e-8)
checks$variance <- check_gst(old_young,"pca_variance.tsv",variance,c("set","libs","pc"),tol=1e-8)
finish_gst(checks,"y10_12")
finish_arrays(arrays,"y11_matrix")
