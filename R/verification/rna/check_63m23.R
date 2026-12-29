# From research/R in mariner_env   Rscript verification/rna/check_63m23.R
# Preserve the two original R calculations as independent oracles.
# All inputs and script copies are staged in a new R temporary directory.
# Omit command-line discovery and setwd. No scientific edits are applied.
source("verification/rna/retention_checks.R")
v <- file.path(study,"verify")
new_results <- list()
for (name in c("v_or","v_ctrl3")) {
  sandbox <- file.path(tempdir(),name)
  dir.create(sandbox)
  files <- if (name=="v_or") c("v_ring1b_keys","v_atac") else c("v_parquet","v_260812")
  for (file in files) stopifnot(file.copy(file.path(v,paste0(file,".tsv")),sandbox))
  code <- readLines(file.path(v,paste0(name,".R")))
  code <- code[!grepl("^(args <-|here <-|setwd\\()",code)]
  staged <- file.path(sandbox,paste0(name,".R"))
  writeLines(code,staged)
  env <- new.env(parent=globalenv())
  source(staged,local=env,chdir=TRUE)
  exported <- file.path(sandbox,paste0(name,".tsv"))
  stopifnot(identical(readLines(exported),readLines(file.path(v,paste0(name,".tsv")))))
  original_values <- if (name=="v_or") env$res else env$out
  current <- read_tsv(tables,if (name=="v_or") "exact_comparisons" else "ctrl3_tests")
  new_results[[name]] <- compare_sheet(current[names(original_values)],original_values,name)
}
# The raw quasi-binomial coefficient and p agree before changing
# the interval quantile. R's default confint for a GLM may profile
# the likelihood. Use the explicitly corresponding Wald t limits here.
report <- read_tsv(tables,"ctrl3_quasi")
fit <- env$g2
coef <- summary(fit)$coefficients[2,]
z <- c(1.96,qt(.975,fit$df.residual))
target <- data.frame(reference_dispersion=env$phi,df=fit$df.residual,log_or=coef[1],se=coef[2],
                     p=coef[4],odds_ratio=exp(coef[1]),lo=exp(coef[1]-z*coef[2]),hi=exp(coef[1]+z*coef[2]),
                     row.names=NULL)
new_results$quasi <- compare_sheet(report[names(target)],target,"quasi-binomial")
uniform <- read_tsv(tables,"uniform_reference")
width <- read_tsv(tables,"masked_widths")
stopifnot(all(width$readable==env$readable),all(uniform$readable_ratio==env$uni))
old <- env$v
relative <- old$col_core/(old$col_Ld+old$col_R)/env$uni
reference <- c(relative,sum(env$co(env$ac,"ns"))/sum(env$fl(env$ac,"ns","B"))/env$uni,
               sum(env$co(env$am,"ns"))/sum(env$fl(env$am,"ns","B"))/env$uni)
new_results$uniform <- compare_sheet(uniform["relative_to_uniform"],data.frame(relative_to_uniform=reference),
                                     "uniform readable background")
x <- read_tsv(tables,"ring1b_extra")
text <- with(x,sprintf("%s key=%s flank=%s: %d/%d vs %d/%d OR %.3f (%.3f-%.3f) p %.3g",
                       test,key,flank,x_core,x_flank,ref_core,ref_flank,sample_or,lo,hi,p))
stopifnot(identical(text,head(readLines(file.path(v,"v_ring1b_extra.log")),8)))
write_checks(do.call(rbind,new_results),"verification/rna/63m23.tsv")
