# 24_offsets/section_24t_signal_signatures.R
# Does the spacing of reported heights identify a processing step?
# Unit is a positive BigWig interval on chr19. For the proxy comparison
# the unit switches to a 50 bp genomic bin, repeated heights included.
# Inputs are the 24p catalog, 24q lengths and original BigWigs.
# Outputs are tables/signatures.tsv, average_grid.tsv and proxy_identity.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24t_signal_signatures.R

library(data.table)
setDTthreads(1L)
source("24_offsets/height_distributions.R")
out <- "24_offsets/tables"
chromosome <- "chr19"
size <- readRDS(file.path(out,"mask",paste0(chromosome,".rds")))$length
sets <- fread(file.path(out,"sets.tsv"),colClasses="character",na.strings="NA")
proxies <- fread(file.path(out,"sets_proxy.tsv"),colClasses="character",na.strings="NA")
norm <- "/media/rs_256/normalization"
plots <- "/data/rs_256/genomewide_plots"
z <- "/data2/rs_256/genomewide_plots/260204_ap_bap1_normalized-control-mutant-late"
inventory <- rbind(sets,proxies)

# 24t.1  Distinguish decimal rounding from integer count multiples ----
# A percentile-scaled signal is rounded to hundredths. A depth-scaled
# RPKM signal may instead be a multiple of its single-read height.
requests <- rbind(inventory[,.(set_id,track,layer="plotted",path)],
                  inventory[base_path!="",.(set_id,track,layer="base",path=base_path)])
requests <- unique(requests,by=c("track","layer","path"))
measured <- grid <- list()
for (i in seq_len(nrow(requests))) {
  p <- requests$path[i]
  x <- read_signal_runs(p,chromosome,size)
  y <- x$height[x$height>0]
  stopifnot(length(y)>0L)
  smallest <- min(y)
  decimal <- mean(abs(100*y-round(100*y))<1e-3)
  integer <- mean(abs(y/smallest-round(y/smallest))<1e-3)
  measured[[i]] <- data.table(n_values=length(y),frac_on_0p01_grid=decimal,v_min=smallest,
          frac_integer_multiple_of_vmin=integer,implied_N_if_RPKM=1e6/(.05*smallest))
  if (requests$set_id[i] %in% c("proxy_k36me3","proxy_mecp2")) {
    # Averaging k tracks places reported values on a grid of 0.01/k.
    grid[[p]] <- data.table(file=basename(p),k=1:12,fraction=vapply(1:12,function(k)
                 mean(abs(y*100*k-round(y*100*k))<1e-2),numeric(1L)))
  }
  if (i%%20L==0L) cat(i,"of",nrow(requests),"signals checked\n")
}
signatures <- cbind(requests,rbindlist(measured))
write_precise(signatures,file.path(out,"signatures.tsv"))
write_precise(rbindlist(grid),file.path(out,"average_grid.tsv"))
# The initial screen uses 0.99 for both checks. The final classification
# in 24v treats >0.98 integer agreement as evidence for the RPKM grid.
signatures[,screen:=fcase(frac_on_0p01_grid>.99,"two decimals",
                          frac_integer_multiple_of_vmin>.99,"integer multiples",default="neither")]
print(signatures[, .N,by=.(layer,screen)])
print(signatures[screen=="neither",.(set_id,track,v_min,frac_on_0p01_grid)])
print(rbindlist(grid)[fraction>.99])

# 24t.2  Match single-file proxies to possible plotted replicates ----
# A rescaled copy should correlate strongly and have nearly constant
# ratios at bins where the reference height is at least one.
candidates <- list(
  ac=Sys.glob(file.path(plots,"H3K27ac[CM]*[0-9].bw")),
  me3=Sys.glob(file.path(plots,"H3K27me3[cm]*[0-9].bw")),
  k36me3=Sys.glob(file.path(norm,"*H3K36me3*_norm_rnorm.bw")),
  mecp2=c(file.path(norm,c("MeCP2Ctrl.bw","MeCP2Mut.bw")),
          Sys.glob(file.path(norm,"*250917*GST*_norm_rnorm.bw"))),
  z=Sys.glob(file.path(z,"sorted_H2AZ_*_late*_rnorm.bw")),
  atac=Sys.glob(file.path(plots,"ATAC[cm]*[0-9].bw")))
queries <- proxies[mark %in% names(candidates) & !(mark=="ac" & condition=="ctrl")]
read_bins <- function(path) expand_signal(read_signal_runs(path,chromosome,size),ceiling(size/50L))
results <- list()
for (i in seq_len(nrow(queries))) {
  proxy <- queries$path[i]
  x <- read_bins(proxy)
  comparisons <- lapply(candidates[[queries$mark[i]]],function(path) {
    if (GenomeInfoDb::seqlengths(rtracklayer::BigWigFile(path))[[chromosome]]!=size) return(NULL)
    y <- read_bins(path)
    usable <- y>=1
    ratio <- x[usable]/y[usable]
    center <- median(ratio)
    within <- if (center>0) mean(abs(ratio/center-1)<.01) else NA_real_
    data.table(proxy=proxy,candidate=path,r=cor(log1p(x),log1p(y)),
               ratio_median=center,frac_within_1pct=within)
  })
  results[[proxy]] <- rbindlist(comparisons)
}
matches <- rbindlist(results)
print(matches[order(-frac_within_1pct,na.last=TRUE),head(.SD,2L),by=proxy])
write_precise(matches,file.path(out,"proxy_identity.tsv"))
cat("Saved physical track signatures and",nrow(matches),"candidate matches in",out,"\n")

