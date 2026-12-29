# From research/R   Rscript verification/rna/check_65m06_07.R
source("verification/rna/meth_verifier_models.R")
variants <- list(v8=read4("island_all.rds",historical),v8b=read4("island_filtered.rds",historical),
                 v8e=read4("island_models_total.rds"),classified=read4("island_models_classified.rds"))
parts <- checks <- list()
for (tag in names(variants)) {
  v <- variants[[tag]]
  parts <- c(parts,verifier_fits(v$models,tag))
  prefix <- if(tag=="classified") "v8e" else tag
  for (what in c("sex","genotype")) {
    name <- paste0(prefix,"_island_tss_",what,".tsv")
    old <- read4(name,if (tag=="classified") file.path(capture4,"verify",tag) else verify4)
    d <- v[[what]]
    if (what=="genotype") {
      d$limma_asin_pct <- round(d$limma_asin_pct,2)
      d$edgeR_QL_pct <- round(d$edgeR_QL_pct,2)
      d$median_ctrl_pct <- round(d$median_ctrl_pct,1)
    }
    key <- paste(tag,what)
    checks[[key]] <- compare_sheet(d[names(old)],old,key,atol=0,rtol=0)
  }
}
diagnostic <- read4("diagnostic_models.rds",historical)
parts <- c(parts,verifier_fits(diagnostic[1:4],"v8c"),verifier_fits(diagnostic[5:8],"v8d"))
offset <- read4("offset_comparison.tsv.gz")
old <- read4("pool_models.rds",file.path(capture4,"pool"))
for (ctx in c("tss","cgi")) for (mark in marks) {
  d <- offset[offset$context==ctx & offset$mark==mark,]
  prior <- old[old$context==ctx & old$mark==mark & old$method=="edgeR" & old$chrom_class=="auto",]
  rows <- region_counts(ctx)
  i <- match(paste(d$chrom,d$start,d$end,sep="/"),arm_key(rows)[prior$row+1L])
  stopifnot(!anyNA(i))
  parts[[paste(ctx,mark)]] <- part4(paste("offset baseline",ctx,mark),d$all_rows,prior$q[i],
                                    tol=1e-12,cut=.05)
}
save4(parts,"06_07_fits")
finish4(checks,"06_07")
