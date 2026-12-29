# Rscript verification/contacts/check_34u.R
# All base measurements, labels, quartets of groups and per-gene IDs
# are checked directly using an isolated source replay. Numerical
# tolerance 1e-10 plus 5e-10 relative on the recorded decimal tables.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
code <- "../investigations/contacts/code"
read_part <- function(name,start,end) {
    path <- file.path(code,name)
    lines <- readLines(path)
    cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
    lines[grep(start,lines):(grep(end,lines) - 1L)]
}
metadata <- read_part("multi25.py","^def metadata[(]","^def tile_table[(]")
measurement <- read_part("gene_context.py","^def measurements[(]","^def assess[(]")
measurement <- measurement[!grepl("^    file_index",measurement)]
stopifnot(!any(grepl("to_csv|to_parquet|open[(]|save[(]|tsv[(]|subprocess",c(measurement,metadata))))
program <- c("import pandas as pd, numpy as np","from pathlib import Path",
     "CMAN=Path('../manifests/chromatin_tracks.tsv')","EMAN=Path('../manifests/evoc_samples.tsv')",
     "CG_M=['mc','hmc','total','fraction']","REF=Path('../investigations/noncg/results')",
     "MASTER=Path('/data2/codex/work/retained/regions/genes_body.parquet')",
     "KEY=['chrom','start','end','gene_id']",metadata,measurement,"d, profiles = measurements()",
     "def selected(mode,context,nq):",
     "    use=d.analysis & (d.ncg>=10)",
     "    if mode!='all': use=use & ~d.black & (d.n_same==0)",
     "    if mode=='long': use=use & (d.width>=50000)",
     "    x=d[use]",
     "    return pd.DataFrame(dict(row_index=x.index+1,k=pd.qcut(x[context],nq,labels=False)+1,",
     "                             u=pd.qcut(x.ub_shift,nq,labels=False)+1))")
reticulate::py_run_string(paste(program,collapse = "\n"))
old <- reticulate::import_main(convert = FALSE)
inputs <- readRDS(file.path(axis_tables,"gene_context_measurements.rds"))
groups <- readRDS(file.path(axis_tables,"gene_context_groups.rds"))
keys <- c("cohort","grouping","n_quantiles","outcome")
locus <- c("chrom","start","end","gene_id")
checks <- list(
   contrasts = check_axis_table("gene_context_contrasts.tsv",keys,
        c("genes","n_HH","n_HL","n_LH","n_LL"),tolerance = 1e-10,signs = c("interaction","lo","hi")),
   samples = check_axis_table("gene_context_samples.tsv",c(keys,"sample"),tolerance = 1e-10),
   alternate = check_axis_table("gene_context_others.tsv",keys,tolerance = 1e-10,signs = "interaction"))
for (nq in c(3L,5L)) {
    name <- paste0("gene_context_",nq,".tsv.gz")
    checks[[name]] <- check_axis_table(name,locus,c("k","u"),tolerance = 1e-10)
}
fields <- c(locus,"name","ncg","analysis","black","width","n_same",
            paste0(rep(c("ub","k36me2","k36me3","gst"),each = 3L),rep(c("_ctrl","_level","_shift"),4L)))
original <- reticulate::py_to_r(old$d[as.list(fields)])
checks$measurements <- check_columns(inputs$genes,original,"gene inputs")
for (name in names(inputs$assays)) {
    actual <- inputs$assays[[name]]
    profile <- old$profiles[[name]]
    labels <- reticulate::py_to_r(profile[[0L]][as.list(c("track","condition","batch","sex"))])
    checks[[paste(name,"labels")]] <- check_columns(actual$samples,labels,paste(name,"sample identities"))
    a <- actual$values
    b <- array_from_file(profile[[1L]])
    colnames(a) <- colnames(b) <- actual$samples$track
    checks[[name]] <- check_columns(a,b,paste(name,"readings"))
    stopifnot(nrow(checks[[name]]) == ncol(b))
}
for (label in names(groups)) {
    parts <- strsplit(label," ",fixed = TRUE)[[1]]
    ref <- reticulate::py_to_r(old$selected(parts[1],parts[2],as.integer(parts[3])))
    checks[[label]] <- check_columns(groups[[label]],ref,label)
}
files <- fread(file.path(axis_prior,"gene_context_files.tsv"))
actual <- data.table(path = files$path,bytes = file.size(files$path),
                 sha256 = vapply(files$path,digest::digest,"",file = TRUE,algo = "sha256"))
checks$files <- check_columns(actual,files,"source files","path")
write_comparisons(checks,"34u.tsv")
