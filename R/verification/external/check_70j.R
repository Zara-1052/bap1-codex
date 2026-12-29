# Rscript verification/external/check_70j.R
# The review used pandas' default TSV decoder. Use its original four
# lab inputs as references only and compare every eligible gene in order.
source("verification/core/compare.R")
source("shared/decimal_input.R")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
files <- file.path(root,c("plots/visualizations/tables/demethylation_ratio_all_genes.tsv",
    "data/tet_ko_gene_signal.tsv","scripts/preprocess_tet_ko_bigwig.R",
    "scripts/viz_sections/section_26_tet_ko_comparison.R"))
log <- readLines("../logs/tet_denominator_review.log")
for (file in files) stopifnot(any(endsWith(log,digest::digest(file=file,algo="sha256"))))
tables <- "70_purkinje/tables"
pd <- reticulate::import("pandas",convert=FALSE)
b <- reticulate::py_to_r(pd$read_table(files[1]))
t <- reticulate::py_to_r(pd$read_table(files[2]))
stopifnot(!anyDuplicated(b$gene),!anyDuplicated(t$gene))
m <- match(b$gene,t$gene)
i <- which(!is.na(m) & is.finite(b$delta_ratio) & is.finite(t$delta_ratio_tet[m]))
x <- t[m[i],]
x$delta_ratio <- b$delta_ratio[i]
x$relative <- x$delta_ratio_tet/pmax(x$ratio_wt,.01)
x$loss <- x$relative== -1
for (state in c("wt","ko")) {
  h <- x[[paste0("hmc_",state)]]
  x[[paste0("redivided_",state)]] <- h/(h+x[[paste0("mc_",state)]])
}
x$raw_difference <- x$redivided_ko-x$redivided_wt
logged <- read.table(text=grep(" below .01 ",log,value=TRUE,fixed=TRUE))
check <- read_tsv(file.path(tables,"denominator_thresholds.tsv"))
stopifnot(identical(check$state,logged$V1),all(check$below==logged$V4),all(check$near==logged$V6))
observed <- reticulate::py_to_r(pd$read_csv(file.path(tables,"denominator_join.tsv.gz"),sep="\t",float_precision="round_trip"))
ev <- list(compare_tables(observed,x,"matched_genes"),
      compare_tables(file.path(tables,"diagnostic.tsv"),"../reviews/tet_legacy/diagnostic.tsv","diagnostic",
           numeric_fields=c("saved_median","redivided_median"),atol=1e-15))
save_comparison(do.call(rbind,ev),"verification/external/70j.tsv")
