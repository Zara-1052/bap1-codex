# Rscript verification/rna/check_94c10.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
input <- file.path(earlier,"gencode")
x <- readRDS(file.path(table_dir,"gencode_loci.rds"))
items <- list()
for (name in names(x)) {
  old <- read_frame(file.path(input,paste0(name,".parquet")))
  items[[name]] <- check_chip(paste("GTF",name),x[[name]],old,tol=0)
}
sites <- do.call(rbind,readRDS(file.path(table_dir,"gencode_sites.rds")))
old <- read_frame(file.path(input,"flags.parquet"))
items$membership <- check_chip("all window assignments",sites,old,tol=0)
file <- "gencode_vM25_check.tsv"
items$summary <- check_chip("priority-free annotation",read_summary(file),read_ref(file),
                    c("gen","label","flag"),tol=1e-10)
finish_chip(items,"10")
