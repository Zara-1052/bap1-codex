# 29_k36/section_29k03_fingerprints.R
# Which plotted tracks reproduce the library-specific peak pattern?
# Unit    A clean peak on chr1, chr9 or chr13, before averaging across libraries.
# Inputs  29k01 scores, 29k02 sample identities, 29c04 masks and 02b BAP1_BINS.
# Outputs 29_k36/tables/ all 288 score-to-track correlations and matched inputs.
# From research/R in mariner_env run
# Rscript 29_k36/section_29k03_fingerprints.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_k36/tables"
metadata <- fread(file.path(out,"k36_metadata.tsv"))
sets <- readRDS(file.path(out,"count_tables.rds"))
masks <- readRDS("29_coding/tables/masks.rds")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
comparison <- c("chr1","chr9","chr13")

# 29k03.1  Remove shared peak height before matching samples ----
# A highly occupied locus can look similar for all twelve libraries.
# Scale the matrix by its pooled positive median, log transform,
# then subtract the mean across samples at that locus.
deviation <- function(x) {
  y <- log2(1+x/median(x[x>0]))
  y-rowMeans(y)
}
measure <- function(mark) {
  assay <- paste0("H3K36me",substring(mark,6L))
  samples <- metadata[mark==assay]
  peaks <- sets[[mark]][chrom %in% comparison]
  eligible <- overlap_flags(peaks,masks)$clean
  peaks <- peaks[eligible]
  stopifnot(nrow(peaks)>3000L,nrow(samples)==12L,
            identical(tail(names(peaks),12L),samples$dba_id))
  x <- as.matrix(peaks[,samples$dba_id,with=FALSE])/(peaks$end-peaks$start)
  y <- vapply(samples$track,function(id)signal_at(peaks,id,bins),numeric(nrow(peaks)))
  similarity <- cor(deviation(x),deviation(y))
  print(round(similarity[1:4,1:4],3))
  ids <- which(matrix(TRUE,nrow=12L,ncol=12L),arr.ind=TRUE)
  i <- ids[,1]
  j <- ids[,2]
  summary <- data.table(mark,regions=nrow(x),dba_id=colnames(x)[i],track=colnames(y)[j],r=similarity[ids],
    expected=i==j,row_best=max.col(similarity,ties.method="first")[i]==j,
    column_best=max.col(t(similarity),ties.method="first")[j]==i)
  list(summary=summary,regions=peaks[,..coordinates],count_density=x,coverage=y)
}

# 29k03.2  Require the best match in both directions ----
# The two marks use different peak sets, so evaluate them independently.
me2 <- measure("k36me2")
me3 <- measure("k36me3")
scores <- rbind(me2$summary,me3$summary)
print(scores[,.(lowest_match=min(r[expected]),largest_off_diagonal=max(r[!expected])),by=mark])
bad <- scores[expected!=row_best | expected!=column_best]
if (nrow(bad)) {
  print(head(bad))
  stop("Discordant peak-to-track fingerprint")
}
write_precise(scores,file.path(out,"k36_fingerprints.tsv"))
saveRDS(list(me2=me2,me3=me3),file.path(out,"matched_measurements.rds"))
cat("Saved sample correlations and underlying measurements in",out,"\n")
