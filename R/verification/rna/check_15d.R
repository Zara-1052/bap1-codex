# From research/R run   Rscript verification/rna/check_15d.R
source("verification/rna/check_table.R")
files <- c("kozareva_groups.tsv","adult_focus.tsv.gz","sepp_focus.tsv",
           as.vector(outer(c("cluster","sub","region","mouse"),c("_umi.tsv.gz","_det.tsv.gz"),paste0)))
key <- readRDS("15_cell_identity/tables/adult_group_index.rds")
prior <- readRDS("verification/rna/kozareva_original_key.rds")
stopifnot(identical(as.integer(key),as.integer(prior)))
cat(length(key),"nuclei in exact group order\n")
checks <- lapply(files,function(file) {
  cat(file,"\n")
  compare_sheet(file.path("15_cell_identity/tables",file),
                file.path("../investigations/cell_identity/results",file),file,
                atol = 1e-12,rtol = 5.01e-10)
})
write_checks(do.call(rbind,checks),"verification/rna/15d.tsv")
