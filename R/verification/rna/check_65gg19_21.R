# Rscript verification/rna/check_65gg19_21.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
ref <- "verification/rna/iterations/gst/gene_models"
extra <- "verification/rna/iterations/gst/matched_features"
checks <- list()
source <- query_genes("matched_baselines.rds")
for (label in names(source)) {
  checks[[label]] <- compare_audit(label,as.data.frame(source[[label]]),by="gene",
                 reference=read4(paste0(label,".tsv.gz"),extra))
}
area <- query_genes("predictor_sensitivity.tsv")
checks$auc <- compare_audit("38 AUC comparisons",area,by=c("label","model"),tol=1e-8,
      reference=read4("predictions.tsv",extra),signs="first_slope")
raw <- query_genes("continuous_inputs.rds")
old <- raw$historical$records
bed <- raw$aligned$records
old$gene <- old$name
bed$gene <- bed$name
bed$chr <- bed$chrom
checks$batch <- compare_audit("continuous baseline and delta",old,reference=read4("matched.tsv.gz",ref))
checks$design <- compare_audit("historical ATAC and H2AK119ub",old,reference=read4("continuous.tsv.gz",ref))
checks$bed <- compare_audit("restored ATAC predictors",bed,by=c("gene","chr","start","end"),
                  reference=read4("continuous.tsv.gz",extra))
checks$r2 <- compare_audit("section24_batch_split_continuous.tsv",tol=1e-8)
checks$corrected <- compare_audit("continuous_bed.tsv",reference=read4("continuous.tsv",extra),tol=1e-8)
checks$partition <- compare_audit("section62_corrected_predictor_sets.tsv",tol=1e-8)
x <- query_genes("section62_inputs.rds")
y <- read_parquet(file.path(work,"retained/noncg/legacy/signals.parquet"),names(x))
for (field in c("start","end")) {
  stopifnot(all(x[[field]]==as.integer(x[[field]])),all(y[[field]]==as.integer(y[[field]])))
  x[[field]] <- as.integer(x[[field]])
  y[[field]] <- as.integer(y[[field]])
}
checks$inputs <- compare_audit("section 62 all windows",x,by=c("chr","start","end"),reference=y,tol=1e-10,
  signs=setdiff(names(x),c("chr","start","end")))
finish_gst(checks,"g19_21")
