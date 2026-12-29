# Rscript verification/contacts/check_34t2.R
# Isolate source() in memory. Original release labels and tile arrays
# supply the comparison. Confirm both added tracks and all per-library
# percentile assignments exactly. Means allow the 10-digit text boundary.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
code <- "../investigations/contacts/code"
paths <- file.path(code,c("joint_marks.py","multi25.py"))
for (f in paths) cat(f,digest::digest(f,file = TRUE,algo = "sha256"),"\n")
joint <- readLines(paths[1])
multi <- readLines(paths[2])
metadata <- multi[grep("^def metadata[(]",multi):(grep("^def tile_table[(]",multi) - 1L)]
part <- joint[grep("^def source[(]",joint):(grep("^def prepare[(]",joint) - 1L)]
stopifnot(!any(grepl("save[(]|open[(]|to_csv|to_parquet|tsv[(]|subprocess",c(metadata,part))))
part <- sub("return d,groups","return d,groups,raw[fields]",part,fixed = TRUE)
snippet <- c("import numpy as np,pandas as pd","from pathlib import Path",
    "CORE=Path('/data2/codex/work/retained')","CACHE=CORE/'contacts'",
    "CMAN=Path('../manifests/chromatin_tracks.tsv')","EMAN=Path('../manifests/evoc_samples.tsv')",
    "CG_M=['mc','hmc','total','fraction']","UK='adult_ub_response'","K3='adult_k36me2_response'",
    joint[grep("^(U0|K0|MARKS|LEVELS|OUTCOMES)=",joint)],metadata,
    "def inputs():","    x=pd.read_parquet(CACHE/'axis25.parquet',use_threads=False)",
    "    return x[x.ncg>=10].reset_index(drop=True)",part,"d,ranks,extra=source()",
    "cuts=pd.DataFrame(dict(U_quintile=pd.qcut(d[UK],5,labels=False)+1,",
    "    level_quintile=pd.qcut(d[K0],5,labels=False)+1,shift_quintile=pd.qcut(d[K3],5,labels=False)+1))")
reticulate::py_run_string(paste(snippet,collapse = "\n"))
py <- reticulate::import_main(convert = FALSE)
r <- readRDS(file.path(axis_tables,"joint_mark_ranks.rds"))
actual <- fread(file.path(axis_tables,"joint_mark_assignments.tsv.gz"))
checks <- list(extra = check_columns(r$raw,reticulate::py_to_r(py$extra),"sensitivity tiles"),
    cuts = check_columns(actual,reticulate::py_to_r(py$cuts),"quintiles"),
    grid = check_axis_table("joint_marks_grid.tsv",c("K_feature","K_quintile","U_quintile","outcome"),
               exact = c("n_increasing","n_gain_1","n_loss_1"),tolerance = 1e-12))
mapping <- c(ub = "adult_ub_response",primary = "adult_k36me2_response",six = "k6")
for (name in names(mapping)) for (index in 1:2) {
    a <- r$ranks[[name]][[index]]
    b <- array_from_file(py$ranks[[mapping[[name]]]][[index - 1L]])
    colnames(b) <- colnames(a)
    id <- paste(name,index)
    checks[[id]] <- check_columns(a,b,id)
    stopifnot(nrow(checks[[id]]) == ncol(b))
}
write_comparisons(checks,"34t2.tsv")
