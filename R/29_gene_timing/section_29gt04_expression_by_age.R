# 29_gene_timing/section_29gt04_expression_by_age.R
# Are genes with high H3K36me2 change distinguished by their RNA response in both age groups?
# Unit    one weighted high-versus-low gene contrast, gene-level effect or RNA library
# Inputs  29gt02 RNA design and profiles, 29gt03 memberships and 29h03 ordered H3K27me3 signals
# Outputs 29_gene_timing/tables/ timing_gene effects, histone estimates, RNA sample values and regression intervals
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt04_expression_by_age.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/timing_models.R")
out <- gene_root
input <- gene_age_input()
d <- input$sites
weights <- fread(file.path(out,"timing_gene_weights.tsv.gz"))
histone <- readRDS("29_timing/tables/signals/plot.rds")$signal
measurements <- c(paste0("log2_",rna_terms),"lnbp","pos","e_me3_d","me3_d","ub_d","ac_d",
                  "k36me2_d","rna_cov_change",trap_groups)

# 29gt04.1  Average gene-level estimates and resample chromosomes ----
# Quantify missing normal expression explicitly. Each weighted arm
# has its own remaining mass, so the two means have separate denominators.
effects <- library_values <- models <- chromatin <- list()
for (group in unique(weights$contrast)) {
  w <- weights[contrast==group]
  i <- match(w$landmark,d$landmark)
  stopifnot(!anyNA(i),identical(d$id10[i],w$id10),identical(d$id25[i],w$id25))
  x <- d[i]
  b <- as.matrix(w[,.(w_high,w_low)])
  stopifnot(all(abs(colSums(b)-1)<1e-10))
  draw <- resample_sides(x$chrom)
  for (field in measurements) {
    v <- x[[field]]
    observed <- is.finite(v)
    result <- gene_contrast(v,b,draw)
    effects[[length(effects)+1L]] <- cbind(contrast=group,measure=field,n=nrow(x),
       eligible=sum(observed),result,n_positive=sum(v>0,na.rm=TRUE),
       n_negative=sum(v<0,na.rm=TRUE),n_unknown=sum(!observed))
  }

  # 29gt04.2  Recalculate the contrast in each of the 24 RNA libraries ----
  # A model on a weighted mean of log counts need not match a
  # weighted mean of DESeq2 log fold changes. Check offsets of 1
  # and 10 normalized counts using the same age-by-genotype design.
  for (offset in c(1,10)) {
    label <- paste0("log_counts_plus_",offset)
    y <- log2(input$counts[i,]+offset)
    upper <- colSums(y*b[,1L])
    lower <- colSums(y*b[,2L])
    difference <- colSums(y*(b[,1L]-b[,2L]))
    models[[length(models)+1L]] <- cbind(rna_change(difference,input$design),
                                          contrast=group,measure=label)
    library_values[[length(library_values)+1L]] <- cbind(contrast=group,measure=label,
         input$meta[,.(sample=accession,stage,condition)],upper=upper,lower=lower,difference=difference)
  }

  # 29gt04.3  Estimate H3K27me3 changes on those same weighted genes ----
  # The histone profiles have four pairs at each age. Use a ratio
  # of mean track heights at the chosen summits for each library.
  by_age <- lapply(age_labels,function(age) {
    z <- histone[[age]]$local
    j <- match(x$landmark,rownames(z))
    stopifnot(!anyNA(j))
    log2(colSums(z[j,]*b[,1L])/colSums(z[j,]*b[,2L]))
  })
  chromatin[[group]] <- cbind(contrast=group,age_effect(by_age[[1L]],by_age[[2L]]))
}
tables <- list(effects=rbindlist(effects),rna_models=rbindlist(models),
               rna_samples=rbindlist(library_values),histone=rbindlist(chromatin))
print(tables$effects[startsWith(measure,"log2"),.(contrast,measure,estimate,chr_low,chr_high)])
print(tables$rna_models[measure=="log_counts_plus_1"])
for (key in names(tables)) write_precise(tables[[key]],file.path(out,paste0("timing_gene_",key,".tsv")))
cat("Saved all expression and H3K27me3 timing estimates in",out,"\n")
