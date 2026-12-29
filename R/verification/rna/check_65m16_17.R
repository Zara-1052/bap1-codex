# From research/R   Rscript verification/rna/check_65m16_17.R
source("verification/rna/meth_context_checks.R")
path <- file.path(capture4,"go")
models <- read4("go_terms.rds")
draws <- read4("go_draws.rds")
checks <- parts <- list()
for (k in 1:12) {
  name <- paste0("draw_",k)
  parts[[name]] <- part4(name,draws$primary[[k]],read4(paste0(name,".rds"),path))
}
parts$other <- part4("draw_v6",draws$alternate,read4("draw_v6.rds",path))
for (k in seq_along(models)) {
  m <- models[[k]]
  b <- read4(sprintf("enrichment_%02d.rds",k),path)
  z <- names(models)[k]
  parts[[paste(z,"query")]] <- part4(paste(z,"query"),as.character(m$genes),as.character(b$genes))
  parts[[paste(z,"universe")]] <- part4(paste(z,"universe"),as.character(m$universe),as.character(b$universe))
  i <- match(m$values$ID,b$values$ID)
  stopifnot(length(i)==nrow(b$values),!anyNA(i),!anyDuplicated(i))
  for (field in names(b$values)) {
    key <- paste(z,field)
    probability <- field %in% c("pvalue","p.adjust","qvalue")
    parts[[key]] <- part4(key,m$values[[field]],b$values[[field]][i],
                              tol=if(probability) 1e-8 else 0,relative=TRUE,cut=if(probability) .05 else NULL)
  }
}
save4(parts,"16_17_models")
for (model in c("lab_default","lab_tested")) {
  n <- if(model=="lab_default") "go_bp_lab_hyper_default.tsv" else "go_bp_lab_hyper_tested_universe.tsv"
  x <- models[[model]]$values
  x$significant <- NULL
  checks[[model]] <- check4(n,x,key="ID",atol=0,rtol=1e-8)
}
checks$top <- check4("go_top_terms.tsv",read4("go_top_terms.tsv"),atol=0,rtol=1e-8)
checks$alternate <- check4("v6_go_top15.tsv",read4("go_alternate_top.tsv"),atol=0,rtol=1e-8)
summary <- read4("go_summary.tsv")
x <- summary[1:18,]
x <- x[!grepl("matched_[0-9]+_default",x$analysis),c("entries","calls")]
names(x) <- c("genes","significant_terms")
checks$counts <- compare_sheet(x,read4("go_summary.tsv",old4)[names(x)],"primary summary")
x <- tail(summary,5)[c("mapped","calls")]
names(x) <- c("genes_mapped","sig_BP_terms")
checks$second <- compare_sheet(x,read4("v6_go_summary.tsv",verify4)[names(x)],"verifier summary")
stopifnot(all(summary$calls[c(5,7,9)]==c(3334,3415,3498)),all(read4("go_related.tsv")$terms==c(184,51,51)))
finish4(checks,"16_17")
