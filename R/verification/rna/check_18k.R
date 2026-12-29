# From research/R run   Rscript verification/rna/check_18k.R
source("verification/rna/local_checks.R")
key <- c("split","direction","subset","flag","unit","normalization","metric")
checks <- rbind(compare_sheet("18_local_rna/historical/tile_effects.tsv.gz",file.path(ref,"tile_effects.tsv.gz"),
                 "tile_effects.tsv.gz",key,signed = c("effect","lo","hi")),
                local_sheet("tile_libraries.tsv.gz",c(key,"sample")))
write_checks(checks,file.path(v,"18k.tsv"))
