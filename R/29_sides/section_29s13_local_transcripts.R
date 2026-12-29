# 29_sides/section_29s13_local_transcripts.R
# Does the same flank lose nuclear RNA after conditioning on new assay measurements?
# Unit    one within-locus H3K36me2 orientation, RNA library panel and summary scale
# Inputs  29s11 paired RNA CPMs, 29s02, 29s04 and 29s12 orientation weights
# Outputs 29_sides/tables/ window_rna_within and window_rna_adjusted effects and library traces
# From research/R in mariner_env run
# Rscript 29_sides/section_29s13_local_transcripts.R

library(data.table)
setDTthreads(1L)
source("29_sides/rna_effects.R")
out <- side_root
d <- side_key()
rna <- readRDS(file.path(out,"paired_flank_rna.rds"))$flanks
measures <- c("ratio","meanlog","pseudocount1","fraction")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s13.1  Orient both ends of each RNA comparison before taking a mean ----
# Only loci with nonzero mass enter. Both ends of the pair can
# contribute to either arm when the K36 splits disagree.
rna_by_band <- function(x) {
  band <- x$region[1L]
  scope <- x$scope[1L]
  selected <- paired_sides(x,d,rep(TRUE,nrow(d)))
  i <- selected$use
  boot <- resample_sides(d$chrom[i])
  zones <- if (scope=="complete") bands else band
  results <- list()
  for (zone in zones) {
    signal <- rna[[zone]]
    stopifnot(identical(rownames(signal$left),d$landmark),identical(rownames(signal$right),d$landmark))
    left <- signal$left[i,]
    right <- signal$right[i,]
    positive <- rowSums(left<=0 | right<=0)==0L
    key <- cbind(data.table(scope=scope,assignment=band,region=zone),
                 selected$stats,positive_each=sum(positive))
    for (measure in measures) {
      values <- paired_rna(left,right,selected$w,boot,measure)
      results[[length(results)+1L]] <- rna_table(cbind(key,measure=measure),values)
    }
  }
  list(samples=rbindlist(lapply(results,"[[","samples")),effects=rbindlist(lapply(results,"[[","effects")))
}

# 29s13.2  Re-estimate the same contrasts under each adjustment set ----
# Compute all pairs and held-out pairs separately. The held set
# is disjoint from the regional RNA training panel in 29h, although
# models that now adjust for RNA within each flank use every pair.
for (extra in c(FALSE,TRUE)) {
  weights <- fixed_sides(extra)
  results <- parallel::mclapply(weights,rna_by_band,mc.cores=workers)
  bad <- which(!vapply(results,is.list,TRUE))
  if (length(bad)) stop("RNA comparison ",bad[1L]," ",results[[bad[1L]]])
  effects <- rbindlist(lapply(results,"[[","effects"))
  samples <- rbindlist(lapply(results,"[[","samples"))
  print(effects[region==assignment & measure=="meanlog" & libraries=="all" &
         scope %in% c("complete","full","within_gene"),.(scope,region,n,estimate,low,high,chr_low,chr_high)])
  prefix <- file.path(out,if (extra) "window_rna_adjusted" else "window_rna_within")
  write_precise(effects,paste0(prefix,".tsv"))
  write_precise(samples,paste0(prefix,"_libraries.tsv.gz"))
  cat("Saved",nrow(effects),"RNA contrasts in",prefix,"\n")
}
