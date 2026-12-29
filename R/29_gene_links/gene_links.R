# 29_gene_links/gene_links.R
# Compare summits and gene bodies at one fixed Ensembl identity.
source("29_reference/reference_alignment.R")
source("29_k36/replicate_panels.R")
link_root <- "29_gene_links/tables"
gene_changes <- c("k36me2_d","k36me3_d","me3_d","k27me1_d","ub_d","ac_d","atac_d",
                  "mc_d","hmc_d","sum_d","share_d")
site_definitions <- c("all","active","inside","one","isolated","early")
linked_sites <- function(use="all") {
  x <- readRDS(file.path(link_root,"linked_sites.rds"))
  x[chrom %in% chromosome_set(use)]
}
# All six selections require both gene-scale RNA measurements.
# A gene classified as 'one' has one linked site before the RNA
# filters. 'inside' requires a complete 4,001 bp nonoverlapping
# window. The 'early' ranking substitutes P12 control acetylation.
representative_sites <- function(q,definition) {
  stopifnot(definition %in% site_definitions)
  observed <- is.finite(q$wb_test_d) & is.finite(q$te_d) & is.finite(q$wb_start) & is.finite(q$rna_cov_change)
  x <- q[observed]
  if (definition!="all") x <- x[wb_base>=100]
  if (definition=="inside") x <- x[strict_inside==TRUE]
  if (definition=="one") x <- x[number==1L]
  if (definition=="isolated") x <- x[overlapping_gene==FALSE]
  score <- if (definition=="early") "e_ac_c" else "ac_c"
  setorderv(x,c(score,"center"),c(-1L,1L))
  unique(x,by="ensembl")
}
# In this small-sample analysis a basic design is evaluated alongside
# richer versions. Keep it distinct from the summit-level 29e design.
gene_site_design <- function(q,mode) {
  if (mode=="raw") return(matrix(0,nrow(q),0L))
  if (mode=="basic") {
    fields <- c("Fold","ub_c","ub_d","ac_c","ac_d","wb_start","loglength","pos","gc","lntss","e_me3_c")
    return(as.matrix(q[,..fields]))
  }
  fields <- c(local_keys,acetyl_keys,"gc","lnref","lntss","cgi","atac_c","e_me3_c","pc_c")
  if (mode %in% c("gene","region")) fields <- c(fields,"wb_start","loglength","pos","k27me1_c","z_c")
  if (mode=="region") fields <- c(fields,"atac_d","pc_d","f_ub_d","f_ac_d","e_me3_d")
  x <- as.matrix(q[,..fields])
  storage.mode(x) <- "double"
  squares <- intersect(c("Fold","ub_d","ac_c","ac_d","pos","wb_start","loglength","gc"),fields)
  nonlinear <- x[,squares,drop=FALSE]^2
  colnames(nonlinear) <- paste0(squares,"_sq")
  levels <- sort(unique(q$chrom),method="radix")[-1L]
  indicator <- vapply(setNames(levels,levels),function(k)as.numeric(q$chrom==k),numeric(nrow(q)))
  cbind(x,nonlinear,indicator)
}
# Unlike the later complete enumeration of five chromosomes, the
# gene comparisons use multinomial draws at every population size.
gene_draws <- function(chrom,seed,n) {
  labels <- sort(unique(chrom),method="radix")
  k <- length(labels)
  rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(as.integer(seed))
  draws <- array_from_file(rng$multinomial(as.integer(k),rep(1/k,k),size=as.integer(n)))
  colnames(draws) <- labels
  stopifnot(all(rowSums(draws)==k))
  draws
}
