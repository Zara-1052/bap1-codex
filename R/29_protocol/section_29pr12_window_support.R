# 29_protocol/section_29pr12_window_support.R
# Which central and flanking windows actually entered the reference-mask comparison?
# Unit    A 4,001 bp summit window or one of six tile-based flanks at the same summit.
# Inputs  29m1 central key, 29s01 complete flanks and 29w03 measurement windows.
# Outputs 29_protocol/tables/mask_comparison_windows.tsv.gz and mask_comparison_sizes.tsv.
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr12_window_support.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "29_protocol/tables"
central <- read.delim("29_polycomb/tables/methyl/connected/methyl_keys_main.tsv")
flanks <- read.delim("29_sides/tables/side_measures.tsv.gz")
measured <- read.delim("29_polycomb/tables/window_rna/mask_windows.tsv.gz")
bands <- data.frame(region=c("inner","near","outer"),first=c(1L,3L,11L),last=c(2L,10L,50L))

# 1. Retain all eligible summits for the central measurement.
# Only summits with complete flanks contribute all other windows.
stopifnot(!anyDuplicated(central$landmark),!anyDuplicated(flanks$landmark),
          all(central$start==central$center-2000L),all(central$end==central$center+2001L))
missing <- anti_join(central,flanks,by=c("landmark","chrom","center"))
stopifnot(nrow(missing)==nrow(central)-nrow(flanks))
cat(nrow(central),"summits,",nrow(missing),"without complete outer support\n")
center <- central %>% transmute(landmark,chrom,start,end,panel="summit",region="center")

# 2. Tile zero starts at the lower multiple of 1,000 containing
# the summit. Convert the two included index limits to half-open
# intervals, excluding tile zero. The summit itself can be anywhere
# within that tile.
side <- function(i) {
  band <- bands[i,]
  tile <- (flanks$center%/%1000L)*1000L
  left <- data.frame(landmark=flanks$landmark,chrom=flanks$chrom,
    start=tile-1000L*band$last,end=tile+1000L*(1L-band$first),
    panel="left",region=band$region)
  right <- data.frame(landmark=flanks$landmark,chrom=flanks$chrom,
    start=tile+1000L*band$first,end=tile+1000L*(band$last+1L),
    panel="right",region=band$region)
  bind_rows(left,right)
}
requested <- bind_rows(center,bind_rows(lapply(seq_len(nrow(bands)),side)))
key <- c("landmark","chrom","start","end","panel","region")
measure <- measured %>% rename(landmark=key)
unmatched <- anti_join(requested,measure,by=key)
if (nrow(unmatched)) {print(unmatched[1,]);stop("Window absent in reference-mask panel")}
windows <- inner_join(requested,measure,by=key,relationship="one-to-one")
stopifnot(all(windows$end-windows$start==windows$bp),
          nrow(windows)==nrow(center)+6*nrow(flanks))
print(filter(windows,landmark==flanks$landmark[1]))
summary <- windows %>% group_by(panel,region) %>%
   summarise(size=n(),minimum=min(bp),maximum=max(bp),.groups="drop")
print(summary)
write_precise(windows,file.path(out,"mask_comparison_windows.tsv.gz"))
write_precise(summary,file.path(out,"mask_comparison_sizes.tsv"))
cat("Saved the comparison population in",out,"\n")

