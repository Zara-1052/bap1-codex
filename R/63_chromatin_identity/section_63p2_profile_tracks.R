# 63_chromatin_identity/section_63p2_profile_tracks.R
# Are the atypical early antibody profiles present in the lab's plotted tracks?
# Unit    A BigWig signal integral near a gene or transcript start, divided by the chromosome total.
# Inputs  63p promoter windows and early genotype BigWigs in the lab plot directory.
# Outputs 63_chromatin_identity/profiles/{bigwig_fractions,identity_tracks}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63p2_profile_tracks.R

source("shared/precision.R")
source("shared/formats.R")
source("63_chromatin_identity/track_counts.R")
out <- "63_chromatin_identity/profiles"
folder <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"genomewide_plots/H2Az_early_genotype_bws")
paths <- sort(Sys.glob(file.path(folder,"*/*.bw")),method="radix")
promoters <- readRDS(file.path(out,"promoters.rds"))$promoters
counts <- read.delim(file.path(out,"promoter_counts.tsv"))
data.table::setDTthreads(1L)

# 1. Use the union of near-start intervals. Covered bases in overlapping
# promoters should enter the numerator once. Gaps contribute zero.
measure_track <- function(path,chrom) {
  reader <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(reader$close())
  length <- reticulate::py_to_r(reader$chroms(chrom))
  v <- read_runs(reader,chrom,0L,length)
  if (any(v[-1,1]<v[-nrow(v),2])) stop("Overlapping intervals in ",path)
  v[is.na(v[,3]),3] <- 0
  integral <- sum((v[,2]-v[,1])*v[,3])
  runs <- IRanges::IRanges(v[,1]+1L,v[,2])
  near <- promoters[[chrom]]
  hits <- IRanges::findOverlaps(runs,near)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  bases <- pmin(v[i,2],IRanges::end(near)[j])-pmax(v[i,1],IRanges::start(near)[j]-1L)
  stopifnot(all(bases>0),integral>0)
  inside <- sum(bases*v[i,3])
  data.frame(path=path,file=basename(path),chrom=chrom,signal=integral,
             near_tss=inside,tss_frac=inside/integral)
}

# 2. Measure all early tracks on both chromosomes. This extends the
# historical 12-track chr11 check to additional controls and H2A.Z.
measurements <- list()
for (chrom in c("chr19","chr11")) {
  for (path in paths) {
    record <- measure_track(path,chrom)
    cat(chrom,record$file,record$tss_frac,"\n")
    measurements[[length(measurements)+1L]] <- record
  }
}
bw <- do.call(rbind,measurements)
bw$sample <- sub("_early_.*","",sub("^sorted_","",bw$file))
write_precise(bw,file.path(out,"bigwig_fractions.tsv"))
print(subset(bw,sample %in% c("H2AZac_mut_3","H2AZub_mut_2"),c(sample,chrom,tss_frac)))

# 3. The first-generation alignments give independent evidence for
# whether later conversion to the lab BigWig introduced a mismatch.
tracks <- subset(bw,chrom=="chr19")
first <- subset(counts,source=="first_copy")
comparison <- rbind(data.frame(source="lab_early_genotype_bigwig",tracks[c("file","tss_frac")]),
                    data.frame(source="first_generation_bam",file=first$library,tss_frac=first$fraction))
write_precise(comparison,file.path(out,"identity_tracks.tsv"))
cat(nrow(comparison),"original-generation and normalized tracks saved in",out,"\n")
