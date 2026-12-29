# Rscript verification/external/check_68g.R
source("verification/core/compare.R")
source("68_nanopore/nano_inputs.R")
ev <- lapply(nano_ids,function(sample) {
  name <- paste0(sample,"_validated.tsv")
  compare_tables(file.path(nano_tables,name),file.path("../investigations/nanopore/results",name),
                 sample,"chrom")
})
save_comparison(do.call(rbind,ev),"verification/external/68g.tsv")
