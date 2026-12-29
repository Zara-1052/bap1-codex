# 94_chipseeker/section_94c16_sampled_peaks.R
# Does the same annotation procedure recover individual workbook labels?
# Unit    A sampled adult workbook test, or one earlier H2AK119ub v2 peak.
# Inputs  94c01 assay rows, ChIPseeker 1.42.1 and UCSC mm10 knownGene 3.10.0.
# Outputs 94_chipseeker/tables/{sampled_tests.rds,sampled_labels.tsv,
#         v2_promoters.rds,v2_promoter_counts.tsv,v2_loss_odds.tsv}.
# From research/R in mariner_env with astra-R run
# Rscript 94_chipseeker/section_94c16_sampled_peaks.R

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(GenomicRanges)
})
source("94_chipseeker/annotation_files.R")
source("94_chipseeker/categories.R")
db <- TxDb.Mmusculus.UCSC.mm10.knownGene
assays <- c("adult_H2AK119ub","adult_ATAC")
seed <- 20261219L
sample_size <- 3000L
older <- "adult_H2AK119ub_v2"

# 1. A DiffBind interval is one-based and includes both endpoints.
# Compare in input order and check both endpoints. Keep every duplicate.
locate_transcripts <- function(x,tss) {
  gr <- GRanges(x$seqnames,IRanges(x$start,x$end))
  ans <- suppressMessages(ChIPseeker::annotatePeak(gr,tssRegion=c(-tss,tss),
                          TxDb=db,verbose=FALSE))
  a <- as.data.frame(ans)
  stopifnot(nrow(a)==nrow(x),all(as.character(a$seqnames)==x$seqnames),
            all(a$start==x$start),all(a$end==x$end))
  data.frame(row=x$row,annotation=as.character(a$annotation),
       distanceToTSS=a$distanceToTSS,geneId=as.character(a$geneId))
}

# 2. Draw rows without replacement after restricting to chr1–19 and X.
# Each draw is shared across both promoter windows. A wider definition
# also changes 'Promoter' into distance bands, so inspect the stripped label.
set.seed(seed)
draws <- scores <- list()
for (label in assays) {
  x <- read_assay("B",label)
  eligible <- x[x$seqnames %in% primary,]
  sample_index <- sample.int(nrow(eligible),sample_size)
  d <- eligible[sample_index,]
  d$source_row <- d$row+1L
  d$draw <- seq_len(nrow(d))
  draws[[label]] <- list(peaks=d)
  for (tss in windows) {
    a <- locate_transcripts(d,tss)
    a$exact <- a$annotation==d$annotation
    a$top <- top_name(a$annotation)==top_name(d$annotation)
    a$distance_equal <- a$distanceToTSS==d$distanceToTSS
    draws[[label]][[as.character(tss)]] <- a
    scores[[paste(label,tss)]] <- data.frame(set=label,tss,n=nrow(a),
      exact=sum(a$exact),top=sum(a$top),distance_equal=sum(a$distance_equal),
      new_promoter=sum(startsWith(a$annotation,"Promoter")),
      lab_promoter=sum(startsWith(d$annotation,"Promoter")))
  }
}
comparison <- do.call(rbind,scores)
print(comparison)
example <- draws[[assays[1]]]
changed <- which(!example[["3000"]]$top)
print(head(data.frame(row=example$peaks$row[changed],old=example$peaks$annotation[changed],
       new=example[["3000"]]$annotation[changed],distance=example$peaks$distanceToTSS[changed])))
saveRDS(draws,file.path(table_dir,"sampled_tests.rds"))
write_precise(comparison,file.path(table_dir,"sampled_labels.tsv"))

# 3. Generation A tested restricted windows directly. Does the promoter
# loss comparison recur in this earlier run? Calculate the concentration
# diagnostic on all rows before restricting chromosomes.
v2 <- read_assay("A",older)
correlation <- with(v2,cor(Fold,Conc_mut-Conc_ctrl))
use <- v2$seqnames %in% primary
g <- v2[use,]
annotation <- locate_transcripts(g,1000L)
g$prom <- startsWith(annotation$annotation,"Promoter")
g$cls[g$cls=="invariant"] <- "unchanged"
counts <- do.call(rbind,lapply(unique(g$cls),function(z) {
  keep <- g$cls==z
  data.frame(cls=z,n=sum(keep),prom=sum(keep & g$prom))
}))
print(counts)
# Use unmodified counts in all four cells in the independent review.
loss <- g$cls=="down"
pd <- sum(g$prom & loss)
pn <- sum(g$prom & !loss)
od <- sum(!g$prom & loss)
on <- sum(!g$prom & !loss)
odds <- data.frame(input=nrow(v2),correlation,eligible=nrow(g),pd,pn,od,on,
                   logOR=log(pd*on/(pn*od)))
print(odds)
saveRDS(list(peaks=g,annotation=annotation,excluded=v2[!use,]),file.path(table_dir,"v2_promoters.rds"))
write_precise(counts,file.path(table_dir,"v2_promoter_counts.tsv"))
write_precise(odds,file.path(table_dir,"v2_loss_odds.tsv"))
cat("Saved",length(draws)*sample_size,"sampled tests and",nrow(g),"earlier tests in",table_dir,"\n")
print(sessionInfo())
