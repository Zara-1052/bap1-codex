# From research/R   Rscript verification/rna/check_65m01_02.R
source("verification/rna/meth_context_checks.R")
checks <- list()
sources <- jsonlite::read_json(file.path(old4,"count_sources.json"),simplifyVector=TRUE)
catalog <- read4("inputs.tsv")
stopifnot(all(unlist(sources) %in% catalog$file),all(catalog$bytes==file.size(catalog$file)))
counts <- read4("context_calls.tsv")
counts$frac_auto <- round(counts$frac_auto,2)
checks[[1]] <- check4("v1_context_counts.tsv",counts,key=c("context","mark"))
checks[[2]] <- check4("count_check.tsv",key=c("context","chrom"))
for (ctx in contexts) {
  z <- region_counts(ctx)
  file <- paste0("counts_",ctx,".tsv.gz")
  b <- read4(file,old4)
  a <- z[names(b)]
  checks[[ctx]] <- check4(file,a,key="row",expected=b,exact=c(keys,"num_contexts","new_sites",grep("[|]",names(b),value=TRUE)),
    rtol=5.01e-12,signed=c("mc_delta","hmc_delta","new_mc_delta","new_hmc_delta"),hits=c("mc_q","hmc_q"))
}
a <- read4("annotated_vs_tested.rds")
b <- read4("annotated_vs_tested.tsv.gz",old4)
rank <- match(a$context,c("genes","promoters","tss","cgi","shores","shelves"))
a <- a[order(as.integer(a$Chromosome),rank,a$annotation_row),names(b)]
checks[["full"]] <- check4("annotated_vs_tested.tsv.gz",print_fields(a,4,"mean_depth_all_cpgs"),expected=b)
for (file in c("annotated_vs_tested_summary.tsv","cpg_use_by_context.tsv")) {
  z <- read4(file)
  checks[[file]] <- check4(file,print_fields(z,4),key=c("context","tested"))
}
finish4(checks,"01_02")
