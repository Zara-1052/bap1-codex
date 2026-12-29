# 29_gene_timing/gene_count_panels.R
# Gene weights remain fixed across all libraries and positions.
source("29_gene_timing/gene_positions.R")
gene_regions <- c("local","tss","interior")
gene_modes <- c("map30","unique","mono")
gene_counts <- function(mark,d) {
  root <- if (mark=="ub") file.path(study_tables,"extension") else study_tables
  file <- file.path(root,paste0("gene_fragment_",mark))
  counts <- fread(paste0(file,"_counts.tsv.gz"))
  totals <- fread(paste0(file,"_depth.tsv"))
  meta <- fread(file.path(root,paste0("coding_",mark,"_libraries.tsv")))
  stopifnot(identical(meta$key,totals$key),!anyDuplicated(meta$key),
            !anyDuplicated(counts,by=c("area","mode","ensembl")))
  for (field in gene_modes) stopifnot(all(totals[[field]]==meta[[field]]))
  list(counts=counts,totals=totals,meta=meta)
}
# Express a measurement as fragments per million passing templates
# per 4,001 bp of measured bases. Interior width depends on the gene.
gene_count_rate <- function(panel,mode_name,area_name,d,per_width_first=FALSE) {
  x <- panel$counts[mode==mode_name & area==area_name]
  stopifnot(setequal(d$ensembl,x$ensembl))
  x <- x[match(d$ensembl,ensembl)]
  n <- as.matrix(x[,panel$meta$key,with=FALSE])
  depth <- panel$totals[[mode_name]]
  expected <- switch(area_name,local=4001L,tss=2000L,interior=d$interior_tiles*1000L)
  stopifnot(all(x$bp==expected),min(n)>=0,min(depth)>0)
  if (per_width_first) return(sweep(n*4001/x$bp*1e6,2L,depth,"/"))
  sweep(n,2L,depth,"/")*1e6*(4001/x$bp)
}
# Independent means can have different sample counts. Use a separate
# variance estimate in each group and Welch-Satterthwaite degrees of freedom.
independent_limits <- function(values,signs) {
  n <- lengths(values)
  stopifnot(all(n>=2L))
  difference <- sum(vapply(values,mean,0)*signs)
  variances <- vapply(values,var,0)/n
  if (sum(variances)==0) return(c(NA_real_,NA_real_))
  df <- sum(variances)^2/sum(variances^2/(n-1L))
  difference+c(-1,1)*qt(.975,df)*sqrt(sum(variances))
}
