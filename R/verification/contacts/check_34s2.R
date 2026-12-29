# Rscript verification/contacts/check_34s2.R
# Independently capture all 87,797 × 7 × 12 terms from the isolated
# original read-only function. Require exact agreement.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
path <- "../investigations/contacts/code/rna_precision.py"
source_code <- readLines(path)
cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
code <- source_code[grep("^def paired_rna[(]",source_code):(grep("^def prepare[(]",source_code) - 1L)]
stopifnot(!any(grepl("save[(]|open[(]|to_csv|to_parquet|tsv[(]|subprocess",code)))
script <- c("import numpy as np,pandas as pd","from pathlib import Path",
     "OUT=Path('../investigations/contacts/results')",
     "LIBS=[f'RNAseqLate{g}{i}' for g in ['Ctrl','Mut'] for i in range(1,8)]",
     "NUM=7", "TERMS=['level','level_squared','shift','shift_level']",
     "GROUPS=['local','100kb','500kb']",code,
     "data=pd.read_parquet('/data2/codex/work/retained/contacts/rna25.parquet',use_threads=False)",
     "values=paired_rna(data)")
reticulate::py_run_string(paste(script,collapse = "\n"))
old <- array_from_file(reticulate::import_main(convert = FALSE)$values)
inputs <- readRDS(file.path(axis_tables,"rna_precision_inputs.rds"))
actual <- inputs$features
stopifnot(identical(dim(old),dim(actual)))
dimnames(old) <- dimnames(actual)
checks <- list()
for (i in 1:7) {
    checks[[i]] <- check_columns(as.data.table(actual[,i, ]),as.data.table(old[,i, ]),paste("pair",i))
}
write_comparisons(checks,"34s2.tsv")
