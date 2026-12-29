# Rscript verification/contacts/check_34p1.R
# Compare every masked rate and missing value, including the rare
# zero denominators. Allow 1e-12 for double sums. All ranks in the
# H2AK119ub response are discrete equalities.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
d <- readRDS(file.path(axis_tables,"atac_mask.rds"))
old <- read_parquet(file.path(axis_retained,"atac_mask.parquet"))
strict <- c("kept_bp","ub_outside",grep("_n$",names(d),value = TRUE))
checks <- list(bin = check_columns(d,old,"masked measurements",c("chrom","start","end"),
                                   fields = names(d),tolerance = 1e-12,exact = strict))
inputs <- fread(file.path(axis_prior,"atac_mask_files.tsv"))
present <- data.table(path = inputs$path, bytes = file.size(inputs$path),
    sha256 = vapply(inputs$path,digest::digest,"",file = TRUE,algo = "sha256"))
checks$inputs <- check_columns(present,inputs,"archived mask inputs","path")
log <- readLines("../investigations/contacts/logs/diagnose_atac-initial.log")
records <- grep("^chr19 ",log,value = TRUE)
zero <- fread(text = paste(records,collapse = "\n"), header = FALSE, col.names =
             c("chrom","start","end","mask","sample_id","sites","total"))
current <- fread(file.path(axis_tables,"atac_zero_denominators.tsv"))
checks$zero <- check_columns(current,zero,"undefined shares",c("chrom","start","end","mask","sample_id"))
write_comparisons(checks,"34p1.tsv")
