# 65_histones/02_crossmark/section_65k2_shared_peaks.R
# Is H3K27ac signal at H3K27me3 peaks confined to nearby active sites?
# Unit    One 4H candidate in the lab's autosomal set, then a date pair.
# Inputs  65h H3K27ac controls, 65j Q15 H3K27ac counts at H3K27me3 peaks.
# Outputs 65_histones/02_crossmark/tables/{neighbourhood,neighbour_shares}.tsv
#         and neighbours.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65k2_shared_peaks.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
peaks <- read.delim(file.path(out,"regions.tsv.gz"))
ac <- subset(peaks,set=="inK27ac" & autosomal)
# The BED is zero-based. Move the left edge one base for GRanges
# while extending both sides by 1 kb.
active <- GRanges(ac$chrom,IRanges(ac$start+1L-1000L,ac$end+1000L))

# 1. One conflicting overlap would not by itself show bivalency.
# This is a proximity test across control peak sets. Count each tested
# row once even if two active peaks fall in its neighbourhood.
proximity <- function(coordinate) {
  path <- file.path(out,"models",paste0(coordinate,"_q15"),"K27ac_inK27me3","input.rds")
  x <- readRDS(path)
  lab <- x$lab
  tested <- GRanges(lab$chr,IRanges(lab$start+as.integer(coordinate=="bed"),lab$end))
  hit <- countOverlaps(tested,active)>0L
  print(table(hit))
  depth <- x$samples$frag_autosomal_q15
  mut <- x$design$genotype=="mut"
  nc <- sweep(x$y,2,depth/1e7,"/")
  lr <- log2((rowMeans(nc[,mut])+.5)/(rowMeans(nc[,!mut])+.5))
  rows <- data.frame(coordinate,peak_id=lab$peak_id,overlap_ac=hit,ratio=lr,
         up=lab$FDR<=.05 & lab$Fold>0,down=lab$FDR<=.05 & lab$Fold<0)

  # 2. Compare mean library shares within each date and then average
  # the log ratios. The ratio of summed overlaps differs from the
  # median of individual site ratios per ten million fragments.
  compare <- function(use,label) {
    share <- colSums(x$y[use,,drop=FALSE])/depth
    by_date <- split(seq_along(share),x$design$date)
    change <- vapply(by_date,function(i)
      log2(mean(share[i[mut[i]]])/mean(share[i[!mut[i]]])),numeric(1))
    summary <- data.frame(coordinate,subset=label,n=sum(use),
      share_log2_mean_of_dates=mean(change),per_date=paste(sprintf("%+.3f",change),collapse=";"),
      depth_median_peak_log2=median(lr[use]),lab_up=sum(rows$up[use]),lab_down=sum(rows$down[use]))
    libraries <- data.frame(coordinate,subset=label,sample=x$samples$sample,date=x$samples$date,
                            genotype=x$samples$genotype,sh=share,date_log2=change[x$samples$date])
    list(summary=summary,libraries=libraries)
  }
  subsets <- list(compare(hit,"overlap_ac"),compare(!hit,"no_overlap_ac"),
                  compare(rep(TRUE,nrow(lab)),"all"))
  list(rows=rows,summary=do.call(rbind,lapply(subsets,"[[","summary")),
       libraries=do.call(rbind,lapply(subsets,"[[","libraries")))
}
reported <- proximity("lab")
bed <- proximity("bed")
print(rbind(reported$summary,bed$summary))
write_precise(rbind(reported$rows,bed$rows),file.path(out,"neighbours.tsv.gz"))
write_precise(rbind(reported$summary,bed$summary),file.path(out,"neighbourhood.tsv"))
write_precise(rbind(reported$libraries,bed$libraries),file.path(out,"neighbour_shares.tsv"))
cat("Saved all tested sites and group summaries in",out,"\n")
