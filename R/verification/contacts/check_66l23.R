# Rscript verification/contacts/check_66l23.R
# All group-average interval keys, support, contexts and per-condition
# measured fractions exact, plus 1e-11 absolute for correlations and
# 9-digit rounded published summaries with 5.1e-9 relative.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
actual <- readRDS(file.path(out,"combined_intervals.rds"))
prior <- read_parquet(file.path(old,"combined_intervals.parquet"))
checks <- list(check_columns(actual,prior,"all common-site sums"))
read <- function(folder,file) fread(file.path(folder,file),integer64 = "character")
for (item in c("inputs","qc","identity","contrasts","previous")) {
    folder <- if (item == "previous") "66_noncg/historical" else out
    reference <- if (item == "previous") "../investigations/noncg/records/width_audit" else old
    x <- read(folder,paste0("combined_",item,".tsv"))
    original <- if (item == "previous") "contrasts" else item
    y <- read(reference,paste0("combined_",original,".tsv"))
    key <- switch(original,inputs = "path",qc = "chr",identity = c("context","field"),
                  contrasts = c("assay","group","subset","context"))
    checks[[item]] <- check_columns(x,y,item,key,
                tolerance = if (item %in% c("inputs","qc")) 0 else 1e-11,
                relative = if (original == "contrasts") 5.1e-9 else 0,exact = grep("^n",names(y),value = TRUE))
    if (original == "contrasts") {
        z <- merge(x,y,by = key)
        stopifnot(identical(sign(z$delta_locus.x),sign(z$delta_locus.y)),
                    identical(sign(z$delta_site.x),sign(z$delta_site.y)))
    }
}
write_comparisons(checks,"66l23.tsv")
