# From research/R in mariner_env run   Rscript verification/rna/check_60p.R
source("verification/rna/check_table.R")
source("60_composition/unmeasured_sources.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
tiny <- matrix(c(50,50),nrow = 1)
stopifnot(abs(least_missing(tiny,10,10,0)$required-.1) < 1e-7,
          least_missing(tiny,0,12,0)$required < 1e-7)
cat("Two equal profiles require exactly 10% substitution to span a 10 pp shift\n")
files <- c("early_tolerance.tsv",paste0("missing_fraction_",c("sum","mod"),".tsv"),
           paste0("unmeasured_limits_",c("sum","mod"),".tsv"),paste0("unmeasured_profiles_",c("sum","mod"),".tsv.gz"))
checks <- lapply(files,function(file) compare_sheet(file.path(out,file),file.path(ref,file),file,atol = 1e-9,rtol = 1e-9))
write_checks(do.call(rbind,checks),"verification/rna/60p.tsv")
