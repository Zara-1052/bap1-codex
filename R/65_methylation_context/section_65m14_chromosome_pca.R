# 65_methylation_context/section_65m14_chromosome_pca.R
# Does the sex-associated principal component persist without chromosomes X and Y?
# Unit    One DNA pool by gene, then by tested interval in each context.
# Inputs  65m01 laboratory fractions and metadata, 65m02 current counts.
# Outputs 65_methylation_context/tables/{pca_models.rds,pca_summary.tsv,pca_loadings.tsv,
#         pca_columns.tsv,pca_chrY_missing.tsv}.
# From research/R run   Rscript 65_methylation_context/section_65m14_chromosome_pca.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_inputs.R")
meta <- read_meta()
ids <- meta$sample_id
lab <- regional_extract("genes","mc")
variance_cutoff <- 1e-10
print(meta)
print(table(lab$rows$Chromosome,rowSums(!is.na(lab$fraction))))

# 1. In the run-5 gene extract, replace a missing fraction by the
# observed mean for that row. An entirely missing gene stays missing.
# Retain rows with sample variance above the Section 85 cutoff.
regional_pca <- function(d,chrom,impute=TRUE) {
  reference <- meta[match(colnames(d),meta$sample_id),]
  if (impute) {
    missing <- which(is.na(d),arr.ind=TRUE)
    means <- rowMeans(d,na.rm=TRUE)
    d[missing] <- means[missing[,1]]
  }
  variance <- matrixStats::rowVars(d,na.rm=TRUE)
  keep <- is.finite(variance) & variance>variance_cutoff & complete.cases(d)
  model <- prcomp(t(d[keep,,drop=FALSE]),center=TRUE,scale.=TRUE)
  percent <- 100*model$sdev^2/sum(model$sdev^2)
  scores <- model$x[,1:3]
  loading <- model$rotation[,1:3]
  relations <- cor(scores,pool_contrasts(reference))
  colnames(relations) <- paste0("r_",colnames(relations))
  summary <- data.frame(features=sum(keep),n_rows=nrow(d),pc=1:3,var_pct=percent[1:3],
                        relations,row.names=NULL)
  list(summary=summary,rows=which(keep),scores=scores,loading=loading,chrom=chrom[keep])
}
example <- regional_pca(lab$fraction[,ids],lab$rows$Chromosome)
print(example$summary)
print(example$scores)

# 2. Repeat with and without X and Y. The sign of a principal component
# is arbitrary. For display in the original two-panel comparison orient
# PC1 toward mutants and PC2 away from males or, on autosomes, batch 2.
models <- share <- na_by_sex <- columns <- list()
for (mark in marks) {
  measured <- regional_extract("genes",mark)
  chromosome <- measured$rows$Chromosome
  groups <- list("all (lab section 85)"=rep(TRUE,length(chromosome)),
      autosomes=chromosome %in% autosomes,"chrX only"=chromosome=="X",
      "chrY only"=chromosome=="Y","all but chrY"=chromosome!="Y","all but chrX"=chromosome!="X")
  for (label in names(groups)) {
    i <- groups[[label]]
    key <- paste0(mark,"_",label)
    m <- regional_pca(measured$fraction[i,ids],chromosome[i])
    models[[key]] <- m
    if (label=="all (lab section 85)") {
      for (chr in c("X","Y")) {
        w <- m$loading[m$chrom==chr,1:2,drop=FALSE]^2
        share[[paste(mark,chr)]] <- data.frame(mark,chr,pc=1:2,n=nrow(w),
          feature_pct=100*nrow(w)/length(m$rows),loading_pct=100*colSums(w),row.names=NULL)
      }
    }
    if (label %in% c("all (lab section 85)","autosomes")) {
      direct <- sign(m$summary$r_G[1])
      second <- if(label=="autosomes") -sign(m$summary$r_B[2]) else -sign(m$summary$r_S[2])
      columns[[key]] <- data.frame(mark,subset=label,meta,
        PC1=m$scores[,1]*direct,PC2=m$scores[,2]*second,PC1_variance=m$summary$var_pct[1],
        PC2_variance=m$summary$var_pct[2],r_genotype=m$summary$r_G[1]*direct,r_sex=m$summary$r_S[2]*second)
    }
  }
  # A second historical check kept the laboratory input column order.
  for (label in c("all","autosomes","chrX")) {
    i <- switch(label,all=groups[[1]],autosomes=groups[[2]],chrX=groups[[3]])
    models[[paste("v2",mark,label,sep="_")]] <- regional_pca(measured$fraction[i,],chromosome[i])
  }
  y <- measured$fraction[chromosome=="Y",ids]
  na_by_sex[[mark]] <- data.frame(mark,sample_id=ids,n=nrow(y),observed=colSums(!is.na(y)),
                       median=apply(y,2,median,na.rm=TRUE),row.names=NULL)
}

# 3. Repeat on the independent count denominator without imputation.
# Each context and chromosome set has its own population of rows.
for (ctx in contexts) {
  data <- region_counts(ctx)
  for (group in c("auto","X")) for (mark in marks) {
    where <- if (group=="auto") data$Chromosome %in% autosomes else data$Chromosome=="X"
    x <- mark_fraction(data[where,],mark,ids)
    use <- complete.cases(x)
    models[[paste(ctx,group,mark,sep="_")]] <- regional_pca(x[use,],data$Chromosome[where][use],impute=FALSE)
  }
}
summary <- bind_rows(lapply(models,"[[","summary"),.id="model")
print(bind_rows(share))
print(bind_rows(na_by_sex))
saveRDS(models,file.path(tables,"pca_models.rds"))
write_precise(summary,file.path(tables,"pca_summary.tsv"))
write_precise(bind_rows(columns),file.path(tables,"pca_columns.tsv"))
write_precise(bind_rows(share),file.path(tables,"pca_loadings.tsv"))
write_precise(bind_rows(na_by_sex),file.path(tables,"pca_chrY_missing.tsv"))
cat("Saved",length(models),"principal component analyses in",tables,"\n")
