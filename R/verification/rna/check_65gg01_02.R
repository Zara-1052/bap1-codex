# Rscript verification/rna/check_65gg01_02.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
input <- query_genes("overlap_inputs.rds")
checks <- list()
for (name in names(input)[1:4]) {
  file <- paste0(name,".tsv.gz")
  checks[[name]] <- compare_audit(file,input[[name]])
}
file <- "interval_records_autosomal_gtf.tsv.gz"
restored <- input$interval_records_autosomal_gtf
restored$end <- restored$last_base_1
checks$gtf <- compare_audit(file,restored,reference=refit_data(file))
counts <- query_genes("overlap_categories.tsv")
checks$categories <- compare_audit("overlap_categories.tsv",counts[!grepl("_gtf",counts$population),])
odds <- query_genes("overlap_odds.tsv")
earlier <- odds[!grepl("_gtf",odds$population),]
checks$published <- compare_audit("overlap_odds.tsv",earlier,tol=1e-8)
checks$replayed <- compare_audit("all_odds.tsv",odds,reference=refit_data("all_odds.tsv"),tol=1e-8)
checks$omitted <- compare_audit("jack.tsv",query_genes("overlap_omissions.tsv"),
                             reference=refit_data("jack.tsv"),tol=1e-10)
finish_gst(checks,"g01_02")
finish_arrays(list(tails("original Fisher probabilities",earlier$ordinary_p,
                          audit_data("overlap_odds.tsv")$ordinary_p),
                   tails("all Fisher probabilities",odds$ordinary_p,
                          refit_data("all_odds.tsv")$ordinary_p)),"g01_02_tails")
