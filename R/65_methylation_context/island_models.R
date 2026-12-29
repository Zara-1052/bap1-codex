# 65_methylation_context/island_models.R
# Compare the laboratory-tested subset at two definitions of depth.
# Tabix columns follow the metadata file, with genotypes interleaved.
source("65_methylation_context/extract_models.R")
tabix_matrix <- function(d,field) {
  as.matrix(d[paste0(field,"_",0:7)])
}

# In this second paired design columns 1–8 are successes and 9–16
# are remaining calls. Each pool contributes once to each side.
# Removing the success intercept forces the average log odds to zero.
success_design <- function(orthogonal,intercept=TRUE) {
  sample <- factor(rep(1:8,2))
  success <- rep(c(1,0),each=8)
  x <- model.matrix(~0+sample)
  if (intercept) x <- cbind(x,Me=success)
  x <- cbind(x,G=success*rep(orthogonal[,"G"],2),S=success*rep(orthogonal[,"S"],2),
             B=success*rep(orthogonal[,"B"],2))
  stopifnot(qr(x)$rank==ncol(x),all(x[9:16,"G"]==0))
  x
}
verify_counts <- function(a,n,terms,intercept=TRUE,filter=TRUE,unit_size=FALSE,dge=TRUE) {
  counts <- cbind(a,n-a)
  colnames(counts) <- c(paste0("Me",1:8),paste0("Un",1:8))
  design <- success_design(terms,intercept)
  keep <- if (filter) rowSums(a)>0 & rowSums(n-a)>0 else rep(TRUE,nrow(a))
  library_size <- if (unit_size) rep(1e6,16) else rep(colSums(n),2)
  if (dge) {
    y <- edgeR::DGEList(counts[keep,],lib.size=library_size)
    fit <- edgeR::glmQLFit(y,design,robust=filter)
  } else {
    fit <- edgeR::glmQLFit(counts[keep,],design,lib.size=library_size,robust=TRUE,legacy=FALSE)
  }
  test <- edgeR::glmQLFTest(fit,coef="G")
  p <- rep(1,nrow(a))
  p[keep] <- test$table$PValue
  q <- p.adjust(p,"BH")
  model <- list(method="edgeR",design=design,beta=test$table$logFC,p=test$table$PValue,
      prior=fit$df.prior,offset=fit$offset,dispersion=fit$dispersion,rows=which(keep))
  list(model=model,q=q,keep=keep,minimum=min(p),prior=median(fit$df.prior))
}

# Use the same CpGs and samples for the angular and count regressions.
# Return individual q-values and complete fitted components for all
# six models, so the two historical design steps can be located exactly.
island_models <- function(data,meta,filter=TRUE,intercept=TRUE) {
  terms <- pool_contrasts(meta)
  control <- terms[,"G"]<0
  models <- genotype <- sex <- detailed <- list()
  for (ctx in c("islands","tss")) {
    d <- data[data$context==ctx & data$tested,]
    n <- tabix_matrix(d,"tot")
    stopifnot(all(d$pass_cpg>0),all(n>0))
    for (mark in marks) {
      label <- paste(ctx,mark,sep="_")
      a <- tabix_matrix(d,mark)
      y <- asin(sqrt(a/n))
      screen <- if (filter) "variance" else "all"
      fit <- verification_angles(y,meta,d$pass_cpg,screen)
      counts <- verify_counts(a,n,terms,intercept,filter)
      models[[label]] <- append(fit$fits,list(edge=counts$model),after=1)
      ql <- fit$q_genotype
      qe <- counts$q
      genotype[[label]] <- data.frame(context=ctx,mark,n=nrow(d),limma_asin_calls=sum(ql<.05),
        limma_asin_pct=100*mean(ql<.05),edgeR_QL_calls=sum(qe<.05,na.rm=TRUE),
        edgeR_QL_pct=100*mean(qe<.05,na.rm=TRUE),edgeR_fit=sum(counts$keep),edgeR_na=sum(is.na(qe)),
        limma_fit=fit$genotype$n_fit,
        median_ctrl_pct=100*median(rowSums(a[,control])/rowSums(n[,control])))
      sex[[label]] <- data.frame(context=ctx,mark,n_fit=fit$genotype$n_fit,fit$sex)
      detailed[[label]] <- data.frame(context=ctx,mark,index=d$index,chrom=d$chrom,start=d$start,end=d$end,
                    pass_cpg=d$pass_cpg,limma_q=ql,edgeR_q=qe)
      cat(label,nrow(d),"rows, edgeR",sum(qe<.05),"angular",sum(ql<.05),"\n")
    }
  }
  list(genotype=dplyr::bind_rows(genotype),sex=dplyr::bind_rows(sex),
       tests=dplyr::bind_rows(detailed),models=unlist(models,recursive=FALSE))
}
# One-to-one coordinate comparison per modification. Neither direction
# nor q-value is used as a join key.
compare_island_calls <- function(before,after) {
  key <- c("context","mark","chrom","start","end")
  stopifnot(!anyDuplicated(before[key]),identical(before[key],after[key]))
  dplyr::bind_rows(lapply(c("limma_q","edgeR_q"),function(test) {
    old <- before[[test]]
    now <- after[[test]]
    data.frame(after[key],test,old_q=old,new_q=now,added=old>=.05 & now<.05,lost=old<.05 & now>=.05)
  }))
}
