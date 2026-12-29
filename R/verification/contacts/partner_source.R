# Isolated, read-only source blocks for exact 35c and 35e–g checks.
# All model choices and measurements are implemented independently in
# 35_partners. The original programs did not save the residual arrays.
source("verification/contacts/compare.R")
source("shared/formats.R")
source("35_partners/equal_distances.R")
source("34_regional/mark_context.R")
study <- "../investigations/contacts"
input <- "35_partners/tables"
r_source <- function(file) {
    path <- file.path("35_partners",file)
    cat(path,digest::digest(file=path,algo="sha256"),"\n")
    readLines(path)
}
definitions <- function(file,first,last) {
    path <- file.path(study,"code",file)
    lines <- readLines(path)
    from <- grep(first,lines)
    to <- grep(last,lines)
    stopifnot(length(from)==1L,length(to)==1L,from<to)
    cat(path,digest::digest(file=path,algo="sha256"),"lines",from,"to",to-1L,"\n")
    lines[from:(to-1L)]
}
# Do not import common.py or a source entry point. Only explicitly selected
# constants, measurements and model definitions enter this namespace.
read_only <- function(lines) {
    bad <- grep("open[(]|to_csv|to_parquet|save[(]|tsv[(]|subprocess|write[(]|unlink|mkdir|__main__",lines)
    if (length(bad)) {print(lines[bad]);stop("Unexpected source operation")}
    reticulate::py_run_string(paste(lines,collapse="\n"))
}
source_base <- c("import numpy as np, pandas as pd, pyarrow as pa",
    "from pathlib import Path","from sklearn.linear_model import Ridge",
    "from sklearn.preprocessing import StandardScaler",
    "pa.set_cpu_count(1);pa.set_io_thread_count(1)",
    "CACHE=Path('/data2/codex/work/retained/contacts')",
    "OUT=Path('../investigations/contacts/results')",
    definitions("axes.py","^UK=","^def benchmark[(]"),
    definitions("age_models.py","^EP=","^def all_models"),
    definitions("rna_adjust.py","^STRUCT=","^def populations[(]"),
    definitions("rna_ablation.py","^def ablate[(]","^def main[(]"),
    definitions("k36_context.py","^DNA=","^REF="))
from_python <- function(name) reticulate::py_to_r(reticulate::import_main(convert=FALSE)[[name]])
terms_equal <- function(current, archive) {
    stopifnot(identical(names(current),names(archive)))
    for (model in names(current)) {
        a <- unname(current[[model]])
        b <- unname(unlist(archive[[model]]))
        if (!identical(a,b)) {print(model);print(a);print(b);stop("Different predictor names or order")}
    }
}
