# From research/R   Rscript verification/rna/check_65m14.R
source("verification/rna/meth_context_checks.R")
analysis <- file.path(capture4,"analysis")
fits <- read4("pca_models.rds")
source <- read_npz(file.path(analysis,"orientation.npz"))
checks <- list()
orientation <- list()
for (id in names(fits)) {
  x <- fits[[id]]
  old_score <- source[[id]][,1:3]
  old_load <- t(source[[paste0(id,"_loading")]])
  pct <- source[[paste0(id,"_variance")]][1:3]
  if (!startsWith(id,"v2_")) pct <- 100*pct
  s <- sign(colSums(old_score*x$scores))
  stopifnot(all(abs(s)==1))
  orientation[[id]] <- data.frame(model=id,pc=1:3,orientation=s)
  fields <- list(scores=sweep(x$scores,2,s,"*"),loadings=sweep(x$loading,2,s,"*"),
                 variance=x$summary$var_pct,features=x$summary$features[1])
  original <- list(scores=old_score,loadings=old_load,variance=pct,
                   features=as.numeric(source[[paste0(id,"_n")]]))
  for (field in names(fields)) {
    label <- paste(id,field)
    checks[[label]] <- part4(label,fields[[field]],original[[field]],tol=if(field=="features") 0 else 1e-9)
  }
}
save4(checks,"14_geometry")
alignment <- do.call(rbind,orientation)
write_precise(alignment,file.path(audit4,"65m14_alignment.tsv"))
summary <- read4("pca_summary.tsv")
stopifnot(all(summary$model==alignment$model),all(summary$pc==alignment$pc))
for (nm in grep("^r_",names(summary),value=TRUE))
  summary[[nm]] <- summary[[nm]]*alignment$orientation
measure <- list()
for(name in c("pca_checks.tsv","pca_exact_by_context.tsv")) {
  expected <- read4(paste0(name,".parquet"),analysis)
  if(name=="pca_checks.tsv") {
    expected <- expected[!expected$subset %in% c("loading share","chrY NA pattern"),]
    key <- paste(expected$mark,expected$subset,expected$pc,sep="_")
    fields <- c("features","n_rows","pc","var_pct",grep("^r_",names(expected),value=TRUE))
  } else {
    key <- paste(expected$context,expected$cls,expected$mark,expected$pc,sep="_")
    fields <- c("features","pc","var_pct",grep("^r_",names(expected),value=TRUE))
  }
  i <- match(key,paste(summary$model,summary$pc,sep="_"))
  stopifnot(!anyNA(i),!anyDuplicated(i))
  measure[[name]] <- compare_sheet(summary[i,fields],expected[fields],name,atol=1e-9,rtol=1e-9,signed=fields)
}
n <- read4("pca_chrY_missing.tsv")
stopifnot(all(n$observed[grepl("-F",n$sample_id)]==2L),all(n$observed[grepl("-M",n$sample_id)]==13L))
v <- read4("v2_pca.tsv",verify4)
for (i in seq_len(nrow(v))) {
  id <- paste("v2",v$mark[i],v$subset[i],sep="_")
  z <- summary[summary$model==id,]
  stopifnot(nrow(z)==3L,all(z$features==v$n_features[i]))
  for (k in 1:3) {
    pc <- paste0("PC",k)
    row <- c(pc,paste0(pc,c("_r_geno","_r_sex","_r_batch")))
    observed <- unlist(z[k,c("var_pct","r_G","r_S","r_B")])
    expected <- unlist(v[i,row])
    stopifnot(max(abs(observed-expected))<.005000000001)
  }
  if(v$subset[i]=="all") {
    load <- subset(read4("pca_loadings.tsv"),mark==v$mark[i] & chr=="X" & pc==2)
    stopifnot(round(load$loading_pct,1)==v$chrX_share_PC2_sqload[i],
        round(load$feature_pct,1)==v$chrX_feature_share[i])
  }
}
finish4(measure,"14")
