# From research/R run   Rscript verification/rna/check_15h.R
source("verification/rna/check_table.R")
out <- "15_cell_identity/tables"
files <- c("annotation.tsv","isoform_estimates.tsv","adult_features.tsv","adult_junctions.tsv","feature_effects.tsv")
checks <- lapply(files,function(file) {
  compare_sheet(file.path(out,file),file.path("../investigations/cell_identity/results",file),
                file,atol = 1e-12,rtol = 5.01e-10,signed = "delta",hits = "p")
})
write_checks(do.call(rbind,checks),"verification/rna/15h.tsv")
j <- read.delim(file.path(out,"adult_junctions.tsv"))
annotation <- subset(j,nzchar(transcripts))
stopifnot(nrow(annotation) == 84L,all(annotation$n_frag == annotation$star_unique))
cat("84 one-library annotated junction counts agree with STAR\n")
