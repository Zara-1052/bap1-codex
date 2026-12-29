# 60_composition/section_60q_active_tiles.R
# Which granule-cell marker candidates overlap active regulatory elements in a second atlas?
# Unit    A 2.5 kb tile, its two P63 accessibility measurements and adult DNA profile
# Inputs  60i tiles, 60f library values, 42 P63 reference peaks, 41 Frank DHSs and mm10 FASTA
# Outputs 60_composition/tables/{tile_activity.rds,tile_chemistry.rds,transfer_eligibility.tsv.gz}
# From research/R in mariner_env run   Rscript 60_composition/section_60q_active_tiles.R

suppressPackageStartupMessages({library(Rsamtools);library(dplyr)})
source("60_composition/library_grid.R")
out <- "60_composition/tables"
tiles <- readRDS(file.path(out,"marker_tiles.rds"))
peaks <- readRDS("42_lineage/tables/anchors.rds")
cpm <- readRDS("42_lineage/tables/gc_cpm.rds")
frank <- readRDS("41_development/tables/frank/anchors.rds")
samples <- paste0(c("sa036","sa057"),":GC_mature_P63")
fasta <- FaFile(genome)
fai <- read.delim(paste0(genome,".fai"),header = FALSE)
lengths <- setNames(fai[[2]],fai[[1]])
available <- readRDS(file.path(out,"late_export_available.rds"))

# 60q.1  Require P63 granule accessibility in both reference preparations
# Test peak midpoints for P63. The historical P60 alternative instead
# uses the full Frank intervals. A quiet comparison excludes even weak
# support in either preparation within the tile or 1 kb on either side.
stopifnot(identical(as.numeric(peaks$order),as.numeric(cpm$order)))
values <- as.matrix(cpm[samples])
active <- rowSums(values >= 4) == 2
strong <- rowSums(values >= 10) == 2
mild <- rowSums(values >= 1) >= 1
points <- peaks %>% transmute(chrom,start = center,end = center+1L)
wide <- tiles %>% transmute(chrom,start = start-1000L,end = end+1000L)
context <- data.frame(tiles[c("chrom","start","end")],mature = overlaps_bed(tiles,points[active, ]),
    strong = overlaps_bed(tiles,points[strong, ]),quiet = !overlaps_bed(wide,points[mild, ]),
    DHS = overlaps_bed(tiles,frank[frank$P60_support >= 2, ]),
    noDHS = !overlaps_bed(wide,frank[frank$P60_support >= 1, ]))
stopifnot(!any(context$mature & context$quiet),!any(context$DHS & context$noDHS))
print(colSums(context[4:8]))

# 60q.2  Compute reference GC fraction across the entire tile
# The denominator remains 2,500 genomic bases, including any ambiguous bases.
context$gc <- NA_real_
for (chr in autosomes) {
  seq <- scanFa(fasta,param = GRanges(chr,IRanges(1L,lengths[chr])))[[1]]
  i <- which(context$chrom == chr)
  span <- Biostrings::Views(seq,start = context$start[i]+1L,end = context$end[i])
  context$gc[i] <- rowSums(Biostrings::letterFrequency(span,c("G","C")))/2500
}
stopifnot(!anyNA(context))
saveRDS(context,file.path(out,"tile_activity.rds"),compress = FALSE)

# 60q.3  Average adult dyad percentages in the selected tiles
# first is the zero-based dyad offset. Exclude an entire tile from the
# integer release if any of its earlier dyads is absent. Clear missing
# values only for cumulative addition, then mask the whole affected tile.
first <- tiles$first
after <- first+tiles$n
absences <- c(0,cumsum(!available))
retained <- absences[after+1L] == absences[first+1L]
eligibility <- data.frame(tiles[c("chrom","start","end")],used_sum = TRUE,used_mod = retained)
readr::write_tsv(eligibility,file.path(out,"transfer_eligibility.tsv.gz"),num_threads = 1)
np <- reticulate::import("numpy",convert = FALSE)
tile_mean <- function(kind,i) {
  y <- read_lab(kind,i)
  if (kind == "mod") y[!available] <- 0
  # Use sequential binary64 addition, matching the recorded prefix sums.
  cumulative <- c(0,array_from_file(np$cumsum(y)))
  average <- (cumulative[after+1L]-cumulative[first+1L])/tiles$n
  if (kind == "mod") average[!retained] <- NA_real_
  average
}
profile <- function(kind) vapply(1:8,function(i) tile_mean(kind,i),numeric(nrow(tiles)))
total <- profile("sum")
hydroxymethyl <- profile("h")
chemistry <- list(sum = total,h = hydroxymethyl,m = total-hydroxymethyl,mod = profile("mod"))
saveRDS(chemistry,file.path(out,"tile_chemistry.rds"),compress = FALSE)
cat(sum(!retained),"whole tiles excluded from mod. Saved context and adult profiles to",out,"\n")
