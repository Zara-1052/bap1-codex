# 63_chromatin_identity/fisher_comparisons.R
# Aggregate the requested IDs only after choosing raw, strand-aware
# (st) or position-only (ns) fragment keys and the promoter policy.
locus_pair <- function(data,ids,key,flank) {
  selected <- data[match(ids,data$library),]
  if (!identical(selected$library,ids)) stop("Unknown library ",setdiff(ids,data$library)[1])
  flanks <- if (flank=="A") c("Ld","pr","R") else c("Ld","R")
  c(core=sum(selected[[paste0(key,"_core")]]),flank=sum(as.matrix(selected[paste0(key,"_",flanks)])))
}
fisher_contrast <- function(test,key,flank,x,ref) {
  tab <- matrix(c(x,ref),nrow=2L,byrow=TRUE)
  fit <- fisher.test(tab)
  data.frame(test=test,key=key,flank=flank,x_core=x[1],x_flank=x[2],ref_core=ref[1],ref_flank=ref[2],
             sample_or=(x[1]/x[2])/(ref[1]/ref[2]),cond_or=unname(fit$estimate),
             lo=fit$conf.int[1],hi=fit$conf.int[2],p=fit$p.value,row.names=NULL)
}
