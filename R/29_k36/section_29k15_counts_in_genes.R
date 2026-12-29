# 29_k36/section_29k15_counts_in_genes.R
# Do the two H3K36 associations depend on measuring tracks or normalized peak counts?
# Unit    one coding gene in one of seven overlapping eligibility sets
# Inputs  29k10 direct gene-body signals and 29k12 midpoint counts
# Outputs 29_k36/tables/scales/ per-gene count and signal measures, membership and rank tests
# From research/R in mariner_env run
# Rscript 29_k36/section_29k15_counts_in_genes.R

library(data.table)
setDTthreads(1L)
source("29_k36/peak_measures.R")
out <- scale_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
scopes <- c("training","holdout","all")
counts2 <- "k36me2_nos8_ratio"
full2 <- "k36me2full_nos8_ratio"
counts3 <- "k36me3_six_ratio"
sources <- c(counts2,full2,counts3,"k36me2_d","k36me3_d","k36me2_rank","k36me3_rank","k36me2_ratio","k36me3_ratio")
readouts <- c("me3_d","ub_d","RNA","workbook_RNA","mc_d","hmc_d","sum_d")
comparisons <- rbind(cbind(rep(sources,each=length(readouts)),rep(readouts,length(sources))),
   matrix(c(counts2,counts3,full2,counts3,counts2,"k36me2_d",counts3,"k36me3_d","k36me2_d","k36me3_d",
            "k36me2_ratio","k36me3_ratio","k36me2_rank","k36me3_rank"),ncol=2L,byrow=TRUE))

# 29k15.1  Separate eligibility from the availability of peak counts ----
# Require ten common CpGs in the current evoC annotation for the new
# panels. The historical panel starts with both nominated peaks and
# the same genomic span. It does not also require ten CpGs.
gene_masks <- function(d) {
  eligible <- d$in_evoC & d$ncg>=10L
  active <- is.finite(d$expression) & d$expression>=100
  counted <- d$k36me2_n>0 & d$k36me3_n>0
  old <- d$same & is.finite(d$me2_fold) & is.finite(d$me3_fold)
  data.table(all=eligible,active=eligible & active,old_both=old,old_both_active=old & active,
             both_counted=eligible & counted,active_counted=eligible & active & counted,
             isolated_active_counted=eligible & active & counted & !d$overlapping_gene)
}

# 29k15.2  Re-rank genes after each chromosome deletion ----
# Retain a separate sample size per pair of outcomes. Only two
# prespecified groups had chromosome jackknife uncertainty limits.
test_pair <- function(i,d,groups) {
  x <- comparisons[i,1L]
  y <- comparisons[i,2L]
  observed <- is.finite(d[[x]]) & is.finite(d[[y]])
  rbindlist(lapply(names(groups),function(key) {
    keep <- observed & groups[[key]]
    fit <- rank_interval(d[[x]][keep],d[[y]][keep],d$chrom[keep],key %in% c("old_both","active_counted"))
    cbind(data.table(subset=key,x=x,y=y),fit)
  }))
}
for (scope in scopes) {
  g <- readRDS(file.path("29_k36/tables/legacy",paste0("gene_units_",scope,".rds")))$genes
  d <- cbind(g,peak_counts(g,"genes"))
  groups <- gene_masks(d)
  stopifnot(!anyNA(groups))
  cat(scope,nrow(d),"genes\n")
  print(colSums(groups))
  print(head(d[groups$active & !groups$active_counted,.(name,k36me2_n,k36me3_n,k36me2_d,k36me3_d)]))
  results <- parallel::mclapply(seq_len(nrow(comparisons)),test_pair,d=d,groups=groups,mc.cores=workers)
  if (any(!vapply(results,is.data.frame,TRUE))) stop("Failed gene comparison in ",scope)
  tests <- rbindlist(results)
  print(tests[subset=="active_counted" & y %in% c("k36me3_d","k36me3_six_ratio")])
  fields <- c("name","chrom","ensembl","bp","expression","k36me2_n","k36me3_n",
              counts2,full2,counts3,"k36me2_d","k36me3_d")
  prefix <- file.path(out,paste0("k36scale_genes_",scope))
  write_precise(tests,paste0(prefix,".tsv"))
  write_precise(d[,..fields],paste0(prefix,"_data.tsv.gz"))
  fwrite(cbind(d[,.(ensembl,name)],groups),paste0(prefix,"_eligibility.tsv.gz"),sep="\t")
}
cat("Saved gene eligibility, counts and associations under",out,"\n")
