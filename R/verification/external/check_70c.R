# Rscript verification/external/check_70c.R
source("verification/core/compare.R")
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream",
          "plots/visualizations/tables")
file <- "demethylation_ratio_all_genes.tsv"
before <- read.delim(file.path(lab,file))
after <- read.delim(file.path("70_purkinje/historical",file))
ev <- compare_tables(after,before,"gene shares","gene")
stopifnot(!anyDuplicated(after$gene),identical(after$gene,before$gene))
save_comparison(ev,"verification/external/70c.tsv")
