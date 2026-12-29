# From research/R   Rscript verification/rna/check_65gc07.R
source("verification/rna/gst_checks.R")
checks <- arrays <- different <- list()
for (version in c("aug","agectrl","agemut")) {
  x <- read_gst(paste0("release_",version,".rds"))$report
  y <- read_results(version)
  j <- match(peak_key(y),peak_key(x))
  stopifnot(length(j)==nrow(x),!anyNA(j),!anyDuplicated(j))
  changed <- which(j!=seq_along(j))
  if(length(changed)) different[[version]] <- data.frame(version,reported=changed,reconstructed=j[changed],
          y[changed,c(key,"FDR","p.value")],FDR_at_position=x$FDR[changed],p_at_position=x$p.value[changed])
  cat(version,"rows out of position",length(changed),"including nonidentical FDR",sum(abs(x$FDR-y$FDR)>1e-12),"\n")
  checks[[version]] <- compare_sheet(x[names(y)],y,version,key,atol=1e-8,rtol=1e-8,hits="FDR",signed="Fold")
  arrays[[paste(version,"q")]] <- part4(paste(version,"q"),x$FDR[j],y$FDR,1e-8,TRUE,cut=.05)
  arrays[[paste(version,"p")]] <- part4(paste(version,"p"),x$p.value[j],y$p.value,1e-8,TRUE,cut=.05)
  arrays[[paste(version,"conc")]] <- part4(paste(version,"log concentrations"),
    as.matrix(x[j,grep("^Conc",names(y))]),as.matrix(y[grep("^Conc",names(y))]),1e-12)
}
if (length(different)) write_precise(do.call(rbind,different),file.path(gst_checks,"65gc07_order.tsv.gz"))
finish_arrays(arrays,"c07_decisions")
finish_gst(checks,"c07")
