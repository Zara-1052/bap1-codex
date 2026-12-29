# Rscript verification/contacts/check_35g.R
# Recreate the unarchived feature matrix by executing only the
# read-only summarizer in private memory. Match every derived field
# exactly before evaluating the regression and interval endpoints.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("35_partners/regions.R")
out <- "35_partners/tables"
code <- "../investigations/contacts/code"
file <- file.path(code,"mirror_histones.py")
text <- readLines(file)
cat(file,digest::digest(file,file = TRUE,algo = "sha256"),"\n")
part <- text[grep("^MEASURES=",text):(grep("^def fit[(]",text) - 1L)]
lines <- readLines(file.path(code,"mirror.py"))
preference <- lines[grep("^def preference[(]",lines):(grep("^def extract[(]",lines) - 1L)]
snippet <- c("import numpy as np,pandas as pd","from pathlib import Path",
    "SAMPLES=[f'{group}_M{j}' for group in ('ctrl','mut') for j in range(1,4)]",
    lines[grep("^BANDS=",lines)],preference,
    "def file25(age,scheme,c):",
    paste0("    return Path(",encodeString(restored,quote='"'),")/'band25'/f'{age}_{scheme}_{c}.npz'"),part,
    "ref=pd.read_parquet('/data2/codex/work/retained/contacts/context25.parquet',columns=['chrom','start','end']+NAMES,use_threads=False)",
    "summaries=summarize(ref).drop(columns=NAMES)")
stopifnot(!any(grepl("open[(]|save[(]|tsv[(]|to_parquet|to_csv|subprocess",snippet)))
reticulate::py_run_string(paste(snippet,collapse = "\n"))
old <- reticulate::py_to_r(reticulate::import_main(convert = FALSE)$summaries)
current <- readRDS(file.path(out,"mirror_histone_features.rds"))
checks <- list(inputs = check_columns(current,old,"all histone inputs"),
    fits = check_axis_table("mirror_histone_fit.tsv",c("outcome","test_half","model"),folder = out),
    changes = check_axis_table("mirror_histone_gains.tsv",c("outcome","test_half","model1","model2"),folder = out))
write_comparisons(checks,"rebuilt/35g.tsv")
