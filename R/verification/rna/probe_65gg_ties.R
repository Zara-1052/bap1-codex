# Rscript verification/rna/probe_65gg_ties.R with mariner_env from research/R.
source("verification/rna/gene_checks.R")
source("65_gst_genes/prediction_models.R")
ref <- "verification/rna/iterations/gst/gene_models"
fits <- query_genes("predictor_fits.rds")
np <- reticulate::import("numpy",convert=FALSE)
for (label in c("baseline_hmc","baseline_hmc_and_ATAC")) {
 x <- fits[[label]]$audit
 d <- read4(paste0(label,"_fit.tsv.gz"),ref)
 y <- as.logical(d$target)
 m <- read_npy(file.path(ref,paste0(label,"_matrix.npy")))
 b <- read_npy(file.path(ref,paste0(label,"_beta.npy")))
 print(head(data.frame(gene=x$gene,source=d$gene),3))
 print(table(x$gene==d$gene))
 print(cbind(x$coefficients,b))
 print(c(max(abs(x$coefficients-b)),max(abs(m-x$design))))
 ordinary <- function(a,z) rowSums(sweep(a,2,z,"*"))
 numpy <- function(a,z,order) {
   as.numeric(reticulate::py_to_r(np$matmul(np$array(a,dtype="float64",order=order),np$array(as.numeric(z)))))
 }
 checks <- list(reference=d$linear,full_F=numpy(m,b,"F"),full_C=numpy(m,b,"C"),
     original_matmul=as.numeric(m%*%b),regenerated=x$linear,
     recomputed_F=numpy(x$design,x$coefficients,"F"),recomputed_C=numpy(x$design,x$coefficients,"C"),
     direct=ordinary(x$design,x$coefficients))
 for (name in names(checks)) {
   p <- checks[[name]]
   ids <- apply(m,1,paste,collapse="@")
   counts <- tapply(p,ids,function(z) length(unique(z)))
   cat(label,name,"AUC",sprintf("%.17g",auc_ranks(p,y)),"unique",length(unique(p)),
       "split",sum(counts>1L),"\n")
   if (any(counts>1L)) {
     i <- which(ids %in% names(counts[counts>1L]))
     print(head(data.frame(i,gene=x$gene[i],y=y[i],score=sprintf("%.17g",p[i])),12))
   }
 }
}
