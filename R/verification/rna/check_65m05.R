# From research/R after replay_65m_verifier.R   Rscript verification/rna/check_65m05.R
source("verification/rna/meth_verifier_models.R")
parts <- checks <- list()
for (tag in c("v4","v4b")) {
  folder <- if(tag=="v4") historical else tables
  prefix <- if(tag=="v4") "unfiltered_extract_" else "extract_"
  models <- read4(paste0(prefix,"fits.rds"),folder)
  parts <- c(parts,verifier_fits(models,tag))
  for (type in c("genotype","sex")) {
    label <- paste0(tag,"_limma_extract_",type,".tsv")
    d <- read4(paste0(prefix,type,".tsv"),folder)
    if (type=="genotype") d$G_pct <- round(d$G_pct,2)
    if (tag=="v4") d$n_fit <- NULL
    checks[[label]] <- check4(label,d,atol=0,rtol=0)
  }
}
save4(parts,"05_fits")
finish4(checks,"05")
