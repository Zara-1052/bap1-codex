# 25_ring1b/section_25ak_relative_gains.R
# Do both comparison pairs support RING1B gains at newly H3K27me3-marked sites?
# Unit    One H2AK119ub summit in the active-site cohort of chapter 29.
# Inputs  25ae peak support, 29l0 site roster and matched control and mutant me3 BEDs.
# Outputs 25_ring1b/tables/support/ full regional assignments and two counts per panel.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ak_relative_gains.R

suppressPackageStartupMessages(library(GenomicRanges))
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
out <- "25_ring1b/tables/support"
peaks <- readRDS(file.path(out,"peak_effects.rds"))
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
panel <- Sys.getenv("BAP1_POLYCOMB_PANEL", "29_polycomb/tables/connected")
fields <- c("landmark","chrom","center")
if (nzchar(panel) && panel != "retained") {
  # Use the independent R roster by default. For a comparison on the
  # historical table alone, set BAP1_POLYCOMB_PANEL=retained.
  sites <- as.data.table(readRDS(file.path(panel,"four_input.rds"))$sites)[,..fields]
  label <- "connected"
} else {
  # Isolate the overlap calculation on the retained upstream roster.
  sites <- as.data.table(read_parquet("../investigations/polycomb/results/rebalance/d.parquet",fields))
  label <- "retained"
}
stopifnot(!anyDuplicated(sites$landmark),!anyDuplicated(sites,by=c("chrom","center")))

# 25ak.1  Test a single summit base within the measured full intervals ----
# The zero-based point becomes a width-one GRanges position. The
# control and mutant me3 files are BED, so add one to their starts.
# This test defines new consensus occupancy, without a per-site FDR.
summit <- GRanges(sites$chrom,IRanges(start=sites$center+1L,width=1L))
inside <- function(genotype) {
  name <- paste0("K27me3_",genotype,".bed")
  b <- fread(file.path(epi,name),header=FALSE,select=1:3)
  body <- GRanges(b$V1,IRanges(b$V2+1L,b$V3))
  countOverlaps(summit,body,ignore.strand=TRUE)
}
sites[,control_me3:=inside("ctrl")]
sites[,mutant_me3:=inside("mut")]
print(table(sites$control_me3,sites$mutant_me3))
stopifnot(all(sites$control_me3==0L))
sites[,relative_new:=mutant_me3>0L]

# 25ak.2  Ask which independent RING1B changes coincide ----
# Compare the physical point to each whole gain peak, irrespective
# of its summit mapping. A RING1B interval is one-based inclusive.
gains <- peaks[call=="gain"]
body <- GRanges(gains$Peak_Chr,IRanges(gains$Peak_Start,gains$Peak_End))
overlap <- findOverlaps(summit,body,ignore.strand=TRUE)
stopifnot(!anyDuplicated(queryHits(overlap)))
index <- rep(NA_integer_,length(summit))
index[queryHits(overlap)] <- subjectHits(overlap)
sites[,source_row:=gains$source_row[index]]
sites[,ring_gain:=!is.na(index)]
sites[,supported:=ring_gain & gains$del_support[index]]
sites[,strict:=ring_gain & gains$del_support_strict[index]]
results <- sites[,.(n=.N,ring_gain=sum(ring_gain),ring_gain_del_support=sum(supported),
                     ring_gain_del_support_strict=sum(strict)),by=relative_new]
print(results)
write_precise(sites,file.path(out,paste0(label,"_relative_sites.tsv.gz")))
write_precise(results,file.path(out,paste0(label,"_relative_gains.tsv")))
cat("Saved",label,"regional support and site assignments in",out,"\n")
