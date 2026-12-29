# 65_gst_runs/section_65gc07_recover_fold.R
# Can the direct depth and laboratory coefficient also recover the displayed Fold?
# Unit    An August genotype peak or an age peak within one genotype.
# Inputs  65ga03 integers, 65gy07 and 65gc06 measured-depth Wald results.
# Outputs 65_gst_runs/tables/release_*.rds. See 65gc08 for summaries.
# For the August prior use OPENBLAS_NUM_THREADS=1 before starting R.
# For the age priors use OPENBLAS_NUM_THREADS=2. GST_REPORT_SET accepts
# aug or agectrl,agemut to run them separately. The verification notes
# show each full run, including numerical sensitivity to this setting.
# From research/R in diffbind run
# Rscript 65_gst_runs/section_65gc07_recover_fold.R

source("65_gst_runs/input_tables.R")
source("65_gst_young/count_models.R")
sample <- read_gst("export_columns.tsv")
tables <- c("aug","agectrl","agemut")
versions <- strsplit(Sys.getenv("GST_REPORT_SET",paste(tables,collapse=",")),",",fixed=TRUE)[[1]]
cat("ashr",as.character(packageVersion("ashr")),"\n")
reports <- parameters <- list()

# 1. Use the same unrounded coefficient and standard error as the
# package's ashr branch. Unlike a Wald test, the posterior mean
# shares information across regions about likely effect size.
for (name in versions) {
  group <- sample[sample$table==name,]
  raw <- read_gst(paste0("raw_",name,".rds"))
  stopifnot(identical(colnames(raw$raw),group$column))
  if (name=="aug") {
    fit <- read_gst("lab_fits/measured.rds",young_tables)
    stopifnot(all(fit$keep),identical(fit$table$rid,peak_key(raw$interval)))
    estimate <- fit$table$lfc
    uncertainty <- fit$table$se
    p <- fit$table$pvalue
    q <- fit$table$padj
    exposure <- fit$size
    condition <- group$genotype
    first <- "mut"
    second <- "ctrl"
  } else {
    g <- sub("age","",name)
    fit <- read_gst(file.path("age_models",g,"orientation_young_first.rds"))
    stopifnot(identical(rownames(fit$design),group$column))
    estimate <- fit$counts$log2FoldChange
    uncertainty <- fit$counts$lfcSE
    p <- fit$counts$pvalue
    q <- fit$counts$padj
    exposure <- fit$factors
    condition <- group$age
    first <- "young"
    second <- "adult"
  }
  parameters[[name]] <- data.frame(table=name,column=group$column,condition,exposure,
                                    coefficient=paste(first,"minus",second))
  cat(name,length(estimate),"Wald estimates,",sum(is.na(p)),"unavailable probabilities\n")
  # The package can initialize a truncated SVD with a random
  # vector. Set its state separately for each report so replaying
  # a single contrast preserves the same starting conditions.
  # The lab seed was not supplied.
  set.seed(20261219L)
  posterior <- ashr::ash(estimate,uncertainty,mixcompdist="normal",method="shrink")
  fold <- posterior$result$PosteriorMean
  posterior_sd <- posterior$result$PosteriorSD

  # 2. Floor the log2 concentration at zero. Display unavailable
  # tests as 1 in the report and keep their status in the fit table.
  normalized <- sweep(raw$raw,2,exposure,"/")
  concentration <- function(x) pmax(log2(rowMeans(x)),0)
  report <- data.frame(raw$interval,strand="*",Conc=concentration(normalized))
  report[[paste0("Conc_",first)]] <- concentration(normalized[,condition==first])
  report[[paste0("Conc_",second)]] <- concentration(normalized[,condition==second])
  report$Fold <- fold
  report$p.value <- ifelse(is.na(p),1,p)
  report$FDR <- ifelse(is.na(q),1,q)
  index <- order(report$FDR,report$p.value)
  calls <- !is.na(q) & q<threshold
  reports[[name]] <- data.frame(table=name,n=length(fold),coefficient=paste(first,"minus",second),
       calls=sum(calls),up=sum(calls & fold>0),down=sum(calls & fold<0),
       signs_changed=sum(sign(fold)!=sign(estimate)),changed_at_calls=sum(calls & sign(fold)!=sign(estimate)),
       median_absolute_reduction=median(abs(estimate)-abs(fold)))
  print(reports[[name]])
  print(head(report[index,],3))
  saveRDS(list(report=report[index,],positions=index,fit=data.frame(estimate,uncertainty,fold,posterior_sd,p,q),
               prior=posterior$fitted_g,summary=reports[[name]],library=parameters[[name]],
               blas_threads=Sys.getenv("OPENBLAS_NUM_THREADS")),file.path(run_tables,paste0("release_",name,".rds")))
  rm(fit,posterior,normalized)
  invisible(gc())
}
cat("Saved reconstructed GST report columns in",run_tables,"\n")
