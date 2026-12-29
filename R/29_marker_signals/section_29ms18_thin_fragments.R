# 29_marker_signals/section_29ms18_thin_fragments.R
# Can lower coverage alone reproduce the weaker H3K27me1–H3K27me3 correlation of shorter genes?
# Unit    one stochastic thinning of all individual long-gene fragment counts
# Inputs  29ms15 retained lengths and 16 measured counts per gene
# Outputs 29_marker_signals/tables/size/ thinning estimates, observed supports, inclusion probabilities and draw checksums
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms18_thin_fragments.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/repeatability.R")
out <- size_root
input <- readRDS(file.path(out,"size_input.rds"))
d <- input$genes
widths <- c(5000L,10000L,25000L,50000L)
repeats <- 150L
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(size_seed)
chosen <- d$expressed & d$long
retained <- d$retained_bp[chosen]
stopifnot(min(retained)>=max(widths))

# 29ms18.1  Set the same expected measured length in each long gene ----
# Each individual fragment survives independently with probability
# target bp / retained bp. This samples throughout a gene and does
# not mimic a contiguous subregion. Keep the original library depth.
records <- panels <- draws <- list()
for (width in widths) {
  probability <- width/retained
  near <- between(d$retained_bp,.75*width,1.25*width)
  short <- d$expressed & !d$long & near
  stopifnot(sum(short)>=100L)
  panels[[as.character(width)]] <- rbind(
    data.table(id=d$id[chosen],bp=width,long=TRUE,probability=probability),
    data.table(id=d$id[short],bp=width,long=FALSE,probability=1))
  prob <- np$asarray(matrix(probability,ncol=1L),dtype="float64")

  # 29ms18.2  Preserve both observed comparisons and all 150 trials ----
  # Restore the original row-major order of gene by library in
  # each assay for the historical binomial generator. Keep a
  # digest of each integer count matrix before transforming it.
  for (iteration in seq.int(-2L,repeats-1L)) {
    selected <- if (iteration== -2L) short else chosen
    population <- if (iteration== -2L) "short" else if (iteration== -1L) "long" else "thinned"
    profiles <- list()
    for (mark in c("me1","adult")) {
      source <- input$observations[[mark]]
      n <- source$n[selected,]
      if (iteration>=0L) {
        counts <- np$ascontiguousarray(n,dtype="int64")
        n <- reticulate::py_to_r(rng$binomial(counts,prob))
      }
      stopifnot(min(n)>=0,all(n<=source$n[selected,]))
      bytes <- writeBin(as.integer(t(n)),raw(),size=4L,endian="little")
      draws[[length(draws)+1L]] <- data.table(bp=width,iteration=iteration,mark=mark,n=nrow(n),samples=ncol(n),
                  sha256=digest::digest(bytes,algo="sha256",serialize=FALSE))
      delta <- half_changes(n,source$depth)
      profiles[[mark]] <- list(median=median(rowMeans(n)),average=rowMeans(delta),
                              consistency=cor(delta[,1L],delta[,2L]))
    }
    x <- profiles$me1
    y <- profiles$adult
    records[[length(records)+1L]] <- data.table(bp=width,iteration=iteration,kind=population,n=sum(selected),
         me1_median=x$median,me3_median=y$median,repeat_me1=x$consistency,repeat_me3=y$consistency,
         pearson=cor(x$average,y$average),rank=cor(x$average,y$average,method="spearman"))
  }
  cat(width,"bp,",sum(short),"expressed short genes compared with",sum(chosen),"long genes\n")
}
results <- rbindlist(records)
print(results[,.(n=first(n),me3_depth=mean(me3_median),me3_repetition=mean(repeat_me3),r=mean(pearson)),by=.(bp,kind)])
write_precise(results,file.path(out,"me1_size_thinning.tsv"))
write_precise(rbindlist(panels),file.path(out,"thinning_genes.tsv.gz"))
write_precise(rbindlist(draws),file.path(out,"thinning_counts.tsv.gz"))
cat("Saved all",length(widths)*repeats,"thinnings and measured controls in",out,"\n")
