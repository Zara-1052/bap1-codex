# Rscript verification/contacts/replay_34s3_failed.R
# Isolate the original and revised covariance calculations. On the
# reconstructed 87-by-87 regional moment matrices recover the first
# failing sign vector. Check every alternate orientation independently.
source("verification/contacts/axis_comparison.R")
source("34_regional/paired_covariance.R")
read_version <- function(file,name) {
    path <- file.path("../investigations/contacts/code",file)
    lines <- readLines(path)
    cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
    part <- lines[grep("^def evaluate[(]",lines):(grep("^def original[(]",lines) - 1L)]
    stopifnot(!any(grepl("open[(]|save[(]|to_csv|to_parquet|tsv[(]|subprocess",part)))
    part[1] <- sub("evaluate",name,part[1],fixed = TRUE)
    part
}
script <- c("import numpy as np","from itertools import product",
    "TERMS=['level','level_squared','shift','shift_level']", "GROUPS=['local','100kb','500kb']",
    read_version("history/rna_precision-permutations.py","attempt"),
    read_version("rna_precision.py","revised"),
    "def check(gram,outcome):",
    "    rows=[]",
    "    initial_failure=None",
    "    for signs in product([-1,1],repeat=7):",
    "        label=''.join('+' if s>0 else '-' for s in signs)",
    "        for design,terms in [('local',range(4)), ('spatial',range(12))]:",
    "            if initial_failure is None:",
    "                try: attempt(gram,outcome,terms,list(range(7)),signs)",
    "                except np.linalg.LinAlgError as e:",
    "                    initial_failure=(label,design,str(e))",
    "            for item in revised(gram,outcome,terms,list(range(7)),signs):",
    "                rows.append([design,label,item[0],float(item[5])])",
    "    return rows, initial_failure")
reticulate::py_run_string(paste(script,collapse = "\n"))
py <- reticulate::import_main(convert = FALSE)
matrices <- readRDS(file.path(axis_tables,"rna_precision_moments.rds"))
new <- fread(file.path(axis_tables,"rna_precision_relabel.tsv"))
checks <- first <- list()
for (name in c("PC1","ub")) {
    outcome <- if (name == "PC1") "fraction" else "total"
    trial <- reticulate::py_to_r(py$check(matrices[[name]],outcome))
    first[[name]] <- data.table(predictor = name,sign = trial[[2]][[1]],design = trial[[2]][[2]],message = trial[[2]][[3]])
    ref <- rbindlist(lapply(trial[[1]],function(x) data.table(design = x[[1]],sign = x[[2]],RNA = x[[3]],partial_r = x[[4]])))
    checks[[name]] <- check_columns(new[predictor == name],ref,name,c("design","sign","RNA"),tolerance = 1e-9)
}
failures <- rbindlist(first)
print(failures)
stopifnot(all(failures$message == "Eigenvalues did not converge"))
fwrite(failures,"verification/contacts/34s3_failed.tsv",sep = "\t")
write_comparisons(checks,"34s3_relabel.tsv")
