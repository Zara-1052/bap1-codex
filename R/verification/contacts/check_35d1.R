# Rscript verification/contacts/check_35d1.R
# Recompute the original cross-batch and RNA terms on the retained
# arrays, with only the read-only functions loaded in isolated memory.
# Check labels and every measurement exactly, including residuals.
source("verification/contacts/axis_comparison.R")
source("35_partners/regions.R")
path <- "../investigations/contacts/code"
read_part <- function(name,first,last) {
    file <- file.path(path,name)
    lines <- readLines(file)
    cat(file,digest::digest(file,file = TRUE,algo = "sha256"),"\n")
    lines[grep(first,lines):(grep(last,lines) - 1L)]
}
snippet <- c("import numpy as np,pandas as pd","from pathlib import Path",
    "from sklearn.linear_model import Ridge","from sklearn.preprocessing import StandardScaler",
    "CACHE=Path('/data2/codex/work/retained/contacts')",
    read_part("axes.py","^UK=","^def benchmark[(]"),
    read_part("age_models.py","^EP=","^def all_models"),
    "LABELS=['fraction','total','mc','hmc']",
    read_part("partner_choice.py","^def methylation_data","^def gather"),
    "values=append_rna(methylation_data(cohort()))")
stopifnot(!any(grepl("open[(]|to_csv|to_parquet|save[(]|tsv[(]|subprocess",snippet)))
reticulate::py_run_string(paste(snippet,collapse = "\n"))
ref <- reticulate::py_to_r(reticulate::import_main(convert = FALSE)$values)
d <- readRDS("35_partners/tables/responses.rds")
checks <- list(responses = check_columns(d,ref,"paired responses"))
files <- fread(file.path(axis_prior,"boundary_files.tsv"))
actual <- data.table(path = files$path,bytes = file.size(files$path),
                    sha256 = vapply(files$path,digest::digest,"",file = TRUE,algo = "sha256"))
checks$inputs <- check_columns(actual,files,"control domains","path")
boundary <- fread(files[basename(path) == "consensus_control.tsv",path])
np <- reticulate::import("numpy",convert = FALSE)
index <- d[, .(start,domain = array_from_file(np$searchsorted(np$array(sort(boundary[chr == .BY$chrom,Coordinate])),
                            np$array(start + 12500L)))),by = chrom]
checks$domains <- check_columns(d,index,"consensus intervals",c("chrom","start"))
write_comparisons(checks,"35d1.tsv")
