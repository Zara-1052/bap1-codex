# From research/R   Rscript verification/rna/check_65gy20.R
source("verification/rna/gst_checks.R")
arrays <- tables <- list()
meta <- read_gst("object_libraries.tsv",young_tables)
settings <- read_gst("object_settings.tsv",young_tables)
archives <- ref_gst(old_young,"archived_runs.tsv",TRUE)
for (age in c("p12","p13")) {
  input <- read_gst(paste0("object_",age,".rds"),young_tables)
  fit <- read_gst(paste0("release_",age,".rds"),young_tables)
  lab <- read_results(age)
  report <- input$report
  for (name in names(report)) if(is.factor(report[[name]])) report[[name]] <- as.character(report[[name]])
  m <- meta[meta$stage==age,]
  q <- settings[settings$stage==age,]
  full <- archives[archives$run==age,]
  stopifnot(q$method=="DESeq2",q$mapq==15,q$blacklist,q$greylist,q$summits==200,q$minOverlap==2L,
     q$first=="mut",q$second=="ctrl",q$design=="~Condition",q$filter_value==1,q$normalization=="lib",
     q$library_method=="full",q$n==nrow(lab),q$calls==full$calls,q$calls_10==0)
  arrays[[paste(age,"depth")]] <- part4(paste(age,"depth"),m$measured,m$observed)
  arrays[[paste(age,"factors")]] <- part4(paste(age,"size factors"),fit$exposure,m$factor,1e-12)
  arrays[[paste(age,"raw")]] <- part4(paste(age,"raw"),input$raw,input$model_counts)
  arrays[[paste(age,"model")]] <- part4(paste(age,"design"),fit$design,cbind(1L,as.integer(m$group=="mut")))
  tables[[paste(age,"object")]] <- compare_sheet(report,lab,paste(age,"object"),key,atol=1e-12,rtol=1e-12,
                                               hits="FDR",signed="Fold")
  tables[[paste(age,"reconstructed")]] <- compare_sheet(fit$report,lab,paste(age,"measured"),key,
                                               atol=1e-8,rtol=1e-8,hits="FDR",signed="Fold")
  i <- match(peak_key(lab),peak_key(fit$report))
  cat(age,"positions not in report order",sum(i!=seq_along(i)),"\n")
  for (field in c("p.value","FDR")) {
    id <- paste(age,field)
    arrays[[id]] <- part4(id,fit$report[[field]][i],lab[[field]],1e-8,TRUE,cut=.05)
  }
}
finish_arrays(arrays,"y20_details")
finish_gst(tables,"y20")
