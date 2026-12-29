# Rscript verification/contacts/check_34n1.R
# Verify every pilot position and depth as an integer and every effect
# including missingness. Allow 1e-12 percentage point summation error.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "34_regional/tables"
prior <- "../investigations/contacts/results"
old <- read_parquet("/data2/codex/work/retained/contacts/pilot25.parquet")
x <- rbindlist(lapply(paste0("chr",1:19), function(ch) readRDS(file.path(out, "pilot25", paste0(ch,".rds")))))
checks <- list(sites = check_columns(x, old, "pilot sites", c("chrom","start"),
                 exact = grep("_n_", names(old), value = TRUE), tolerance = 1e-12))
# Older packed inputs and code are archived identities, separate from
# independently regenerated 01 and 66 measurement arrays.
files <- fread(file.path(prior, "pilot_files.tsv"))
files[, actual := vapply(path, digest::digest, algo = "sha256", file = TRUE, FUN.VALUE = "")]
files[, actual_bytes := file.size(path)]
fwrite(files, "verification/contacts/34n1_files.tsv", sep = "\t")
checks$identity <- check_columns(files[, .(path, bytes = actual_bytes, sha256 = actual)],
         files[, .(path, bytes, sha256)], "reference version", "path")
write_comparisons(checks, "34n1.tsv")
