# 29_gene_links/section_29g03_summit_gene_response.R
# Do the matched summit groups differ in held-out RNA and whole-gene chromatin?
# Unit    an available weighted measurement or one of four held-out library pairs
# Inputs  29g01 annotated summit and workbook data, 29g02 successful weights and 03b H3K27me3 heights
# Outputs 29_gene_links/tables/ chromosomal limits, per-mark paired tests and feature denominators
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g03_summit_gene_response.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/gene_links.R")
out <- link_root
scopes <- c("training","holdout","all")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
outcomes <- c("wb_start","wb_test_c","wb_test_m","wb_test_d","wb_d","te_d","rna_cov_change","rna_near_100_change",
     "me3_c","me3_d","ac_d","ub_d","k36me2_d","k36me3_d","z_d","atac_d","pc_d","sum_d","hmc_d","f_sum_d","f_hmc_d",
     "pos","loglength","Fold","lnref","e_me3_d","e_ub_d","e_ac_d",paste0("gene_",gene_changes))
samples <- c(paste0("wb_ctrl",rna_held),paste0("wb_mut",rna_held))
me3 <- me3_library_signals(linked_sites())$local

# 29g03.1  Compare the held RNA and chromatin readouts ----
# The four RNA pairs did not choose or match the genes. Measure the
# same high-minus-low difference within each, then subtract control
# from mutant. Do not test the H3K27me3 ratio after selecting on it.
test_libraries <- function(x,w) {
  delta <- w$w_high-w$w_low
  RNA <- as.matrix(x[,..samples])
  contrast <- as.vector(crossprod(delta,RNA))
  estimates <- contrast[5:8]-contrast[1:4]
  tested <- cbind(data.table(feature="wb_test_d"),paired_interval(estimates))
  traces <- list(rna=data.table(pair=1:4,control=contrast[1:4],mutant=contrast[5:8],delta=estimates))
  if (w$score[1L]!="me3_d") {
    y <- me3[w$landmark,,drop=FALSE]
    high <- as.vector(crossprod(w$w_high,y))
    low <- as.vector(crossprod(w$w_low,y))
    ratio <- log2(high/low)
    histone <- cbind(data.table(feature="me3_ratio"),pair_effects(high,low))
    tested <- rbind(tested,histone,fill=TRUE)
    traces$me3 <- data.table(pair=1:4,control=ratio[1:4],mutant=ratio[5:8],delta=ratio[5:8]-ratio[1:4])
  }
  list(test=tested,pairs=rbindlist(traces,idcol="assay"))
}

# 29g03.2  Hold weights fixed while resampling chromosomes ----
# Some supplementary measures are missing. Renormalize each arm
# over the available sites for that measure. Save its actual sample
# size beside the source-style summaries. Reuse the same genomic
# draw for both arms and every measured outcome.
measure_links <- function(w,d) {
  x <- d[match(w$landmark,landmark)]
  stopifnot(identical(x$landmark,w$landmark),identical(x$ensembl,w$ensembl),!anyDuplicated(w$ensembl))
  id <- w[1L,.(definition,score,mode)]
  draws <- gene_draws(x$chrom,1309845L,2000L)
  values <- weighted_site_effects(x,w$w_high,w$w_low,fields=outcomes,draws=draws)
  setnames(values,c("chr_lower","chr_upper"),c("chr_low","chr_high"))
  library <- test_libraries(x,w)
  list(effects=cbind(id,values),libraries=cbind(id,library$test),pairs=cbind(id,library$pairs))
}

# 29g03.3  Inspect each biological comparison before pooling the reports ----
for (scope in scopes) {
  prefix <- file.path(out,paste0("genelink_",scope,"_"))
  d <- linked_sites(scope)
  weights <- readRDS(paste0(prefix,"weights.rds"))
  models <- split(weights,by=c("definition","score","mode"),sorted=FALSE)
  results <- parallel::mclapply(models,measure_links,d=d,mc.cores=workers)
  bad <- which(!vapply(results,is.list,TRUE))
  if (length(bad)) stop(names(results)[bad[1L]]," ",results[[bad[1L]]])
  effects <- rbindlist(lapply(results,"[[","effects"))
  libraries <- rbindlist(lapply(results,"[[","libraries"),fill=TRUE)
  pairs <- rbindlist(lapply(results,"[[","pairs"))
  print(effects[definition=="active" & mode=="gene" &
        feature %in% c("me3_d","gene_me3_d","wb_test_d","te_d","gene_sum_d"),
        .(score,feature,n_high,n_low,difference,chr_low,chr_high)])
  write_precise(effects[,!c("n_high","n_low")],paste0(prefix,"effects.tsv.gz"))
  write_precise(effects[,.(definition,score,mode,feature,n_high,n_low)],paste0(prefix,"denominators.tsv.gz"))
  write_precise(libraries,paste0(prefix,"libraries.tsv.gz"))
  write_precise(pairs,paste0(prefix,"paired_signals.tsv.gz"))
}
cat("Saved one-site and gene responses under",out,"\n")
