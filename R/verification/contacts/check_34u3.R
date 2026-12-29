# Rscript verification/contacts/check_34u3.R
# Recover both failure points in isolated memory copies. Redirect
# every write to a local dictionary before execution. Continue beyond
# the old assertion only in a separate diagnostic pass. Compare the
# 32-bit fitted coefficients to 1e-10 because the library designs
# use different linear solvers. Sample contrasts must be bit-identical.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
code <- "../investigations/contacts/code"
read_part <- function(file,first,last) {
    path <- file.path(code,file)
    cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
    x <- readLines(path)
    x[grep(first,x):(grep(last,x) - 1L)]
}
meta <- read_part("multi25.py","^def metadata[(]","^def tile_table[(]")
fit <- read_part("multi25.py","^def library_model[(]","^def compare_groups[(]")
preamble <- c("import pandas as pd, numpy as np, statsmodels.api as sm","from pathlib import Path",
     "CMAN=Path('../manifests/chromatin_tracks.tsv')","EMAN=Path('../manifests/evoc_samples.tsv')",
     "CG_M=['mc','hmc','total','fraction']","REF=Path('../investigations/noncg/results')",
     "MASTER=Path('/data2/codex/work/retained/regions/genes_body.parquet')",
     "KEY=['chrom','start','end','gene_id']",meta,fit,
     "captured={}","def retain_table(d,n): captured[n]=d.copy()")
snippet <- function(version) {
    lines <- read_part(paste0("history/gene_context-",version,".py"),"^def measurements[(]","^if __name__")
    lines <- lines[!grepl("^    file_index",lines)]
    lines <- gsub("tsv(","retain_table(",lines,fixed = TRUE)
    stopifnot(!any(grepl("to_csv|to_parquet|open[(]|write[(]|save[(]|tsv[(]|subprocess",lines)))
    lines
}
reticulate::py_run_string(paste(preamble,collapse = "\n"))
failures <- list()
for (version in c("metadata","float32")) {
    source <- snippet(version)
    success <- tryCatch({
        reticulate::py_run_string(paste(c(source,"assess()"),collapse = "\n"))
        "unexpected pass"
    },error = function(e) conditionMessage(e))
    failures[[version]] <- success
    cat(success,"\n")
}
stopifnot(grepl("KeyError: 'sex'",failures$metadata,fixed = TRUE),
          grepl("2.38418578e-07",failures$float32,fixed = TRUE))
# Capture only the numerical consequences. The initial program did not
# complete these rows and never produced a valid full float32 release.
assertion <- grep("np.testing.assert_allclose(effect",source,fixed = TRUE)
stopifnot(length(assertion) == 1L)
source[assertion] <- "                    pass"
reticulate::py_run_string(paste(c(source,"assess()"),collapse = "\n"))
old <- reticulate::import_main(convert = FALSE)
historical <- "34_regional/historical"
tests <- fread(file.path(historical,"gene_float32_tests.tsv"))
samples <- fread(file.path(historical,"gene_float32_samples.tsv"))
keys <- c("cohort","grouping","n_quantiles","outcome")
checks <- list()
for (name in c("contrasts","samples")) {
    path <- paste0("gene_context_",name,".tsv")
    ref <- as.data.table(reticulate::py_to_r(old$captured[[path]]))[grepl("^(adult|P12)_",outcome)]
    if (name == "samples") {
        checks$samples <- check_columns(samples,ref,name,c(keys,"sample"),fields = names(samples))
    } else {
        checks$fits <- check_columns(tests,ref,name,keys,fields = c("interaction","se","lo","hi","p","df"),
                                     tolerance = 1e-10,exact = "df")
    }
}
early <- tests[failed == TRUE][1L]
print(early)
stopifnot(early$outcome == "adult_hmc", early$n_quantiles == 5L,
          abs(abs(early$difference) - 2.38418578e-07) < 1e-13)
corrected <- fread(file.path(axis_tables,"gene_context_contrasts.tsv"))
change <- merge(tests,corrected,by = keys,suffixes = c("_float32","_double"))
change[, change := interaction_double - interaction_float32]
change[, sign_changed := sign(interaction_double) != sign(interaction_float32)]
change[, nominal_changed := (p_double < .05) != (p_float32 < .05)]
print(change[, .(n = .N,failed_if_continued = sum(failed),largest = max(abs(change)),
         signs = sum(sign_changed),nominal = sum(nominal_changed))])
write_precise(change,"verification/contacts/34u3_changes.tsv")
write_comparisons(checks,"34u3.tsv")
