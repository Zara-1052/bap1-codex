# 97_chromatin_discussion/section_97c05b_peak_definition.R
# What did the earlier peak-based label 'bivalent' actually select?
# Unit    A readable 50 bp autosomal bin and one adult H2AK119ub library.
# Inputs  22a masks, 22d midpoint counts, 02b signal grids, control BEDs and 24e library identities.
# Outputs tables/bivalent_bins.tsv.gz, bivalent_chromosomes.tsv, bivalent_libraries.tsv and bivalent_effects.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c05b_peak_definition.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
beds <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
signals <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
ub <- "22_ubiquitin/tables"
crosswalk <- fread("24_scale/tables/trace/version_hashes.tsv",select=c("lib","date","srr","track","genotype"),
                    colClasses=list(character="date"))
controls <- c(me3="K27me3",k4="K4me3",ac="K27ac",atac="ATAC")
files <- file.path(beds,paste0(controls,"_ctrl.bed"))
peaks <- setNames(lapply(files,read_bed),names(controls))
sources <- data.table(mark=names(controls),file=basename(files),autosomal=vapply(peaks,nrow,1L),
           sha256=vapply(files,function(f) digest::digest(file=f,algo="sha256"),""))
print(sources)
write_precise(sources,file.path(out,"bivalent_peak_files.tsv"))

# 1. The published discussion calls this a two-mark overlap.
# The class in 22a also accepted H3K27ac or ATAC in place of H3K4me3.
# Compare the two definitions using the same binning and readability.
# A separate sensitivity requires that the two BED intervals actually
# share a base. Converting [start,end) to [start+1,end] preserves width.
intersecting_bases <- function(a,b) {
  interval <- function(d) GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
  hits <- GenomicRanges::findOverlaps(interval(a),interval(b))
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  data.table(chrom=a$chrom[i],start=pmax(a$start[i],b$start[j]),end=pmin(a$end[i],b$end[j]))
}
peaks$shared <- intersecting_bases(peaks$me3,peaks$k4)
stopifnot(all(peaks$shared$end>peaks$shared$start))
one_chromosome <- function(chr) {
  lab <- readRDS(file.path(ub,"labels",paste0(chr,".rds")))$lab
  n <- length(lab)
  hit <- lapply(peaks,function(d) overlap_bins(d[chrom==chr],n))
  broad <- hit$me3 & (hit$k4 | hit$ac | hit$atac) & lab!=7L
  narrow <- hit$me3 & hit$k4 & lab!=7L
  exact <- hit$shared & lab!=7L
  stopifnot(identical(broad,lab==5L),all(!narrow|broad),all(!exact|narrow))
  index <- which(broad)
  members <- data.table(chrom=chr,start=(index-1L)*50L,end=index*50L,
              k4=hit$k4[index],ac=hit$ac[index],atac=hit$atac[index],
              same_bin=narrow[index],shared_base=exact[index])

  # 2. Each midpoint contributes once. Integrated coverage includes
  # every base beneath the plotted signal. Measure both on each subset.
  selections <- list(any_activity=index,k4_same_bin=which(narrow),k4_shared_base=which(exact))
  tallies <- rbindlist(lapply(seq_len(nrow(crosswalk)),function(i) {
    lib <- crosswalk[i]
    mid <- readRDS(file.path(ub,"midpoints",paste0(lib$srr,"_",chr,".rds")))
    signal <- read_track(chr,lib$track,signals)
    stopifnot(length(mid)==n,length(signal)==n,!broad[n])
    data.table(chr=chr,lib=lib$lib,definition=names(selections),
         bins=lengths(selections),n_midpoint=vapply(selections,function(j)sum(mid[j]),0),
         intensity=vapply(selections,function(j)50*sum(signal[j]),0),
         readable_n=sum(mid[lab!=7L]),readable_intensity=50*sum(signal[lab!=7L]))
  }))
  cat(chr,nrow(members),"bins in 22a,",sum(narrow),"with H3K4me3\n")
  list(positions=members,counts=tallies)
}
first <- one_chromosome("chr1")
print(head(first$positions[same_bin==FALSE]))
print(first$counts[lib=="Ctrl1"])
records <- c(list(first),lapply(mouse_autosomes[-1],one_chromosome))
positions <- rbindlist(lapply(records,"[[","positions"))
counts <- rbindlist(lapply(records,"[[","counts"))

# 3. The plotted class effect is a ratio of arithmetic means on each
# date. The two share effects average log2 values within genotype.
libraries <- counts[,.(bins=sum(bins),n_midpoint=sum(n_midpoint),intensity=sum(intensity),
            readable_n=sum(readable_n),readable_intensity=sum(readable_intensity)),
            by=.(definition,lib)]
libraries <- merge(libraries,crosswalk,by="lib")
libraries[,midpoint_share:=n_midpoint/readable_n]
libraries[,coverage_share:=intensity/readable_intensity]
stopifnot(nrow(libraries)==3L*nrow(crosswalk),min(libraries$n_midpoint)>0)
delta <- function(x,g) mean(log2(x[g=="mut"]))-mean(log2(x[g=="ctrl"]))
dated <- libraries[,.(bins=unique(bins),midpoint=delta(midpoint_share,genotype),
           coverage=delta(coverage_share,genotype),
           plotted=log2(mean(intensity[genotype=="mut"])/mean(intensity[genotype=="ctrl"]))),
           by=.(definition,date)]
effects <- dated[,.(bins=unique(bins),dates=.N,negative_midpoint=sum(midpoint<0),
         negative_plotted=sum(plotted<0),midpoint=mean(midpoint),coverage=mean(coverage),
         plotted=mean(plotted)),by=definition]
print(effects)
write_precise(positions,file.path(out,"bivalent_bins.tsv.gz"))
write_precise(counts,file.path(out,"bivalent_chromosomes.tsv"))
write_precise(libraries,file.path(out,"bivalent_libraries.tsv"))
write_precise(dated,file.path(out,"bivalent_dates.tsv"))
write_precise(effects,file.path(out,"bivalent_effects.tsv"))
cat("Saved the coded and text-based definitions in",out,"\n")
