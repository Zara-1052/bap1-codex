# 29_contacts/section_29z12_locus_profiles.R
# How do chromatin signals and CpG modification vary across the two Zic promoters and their partners?
# Unit    a 1 kb tile or named interval on chromosome 9, in each library or pool
# Inputs  01b common CpGs, 02b 50 bp grids, 03b summit panels, 29p02 and 29z03 regions
# Outputs 29_contacts/tables/ zic_tracks.rds, zic_profiles.rds, PC1 and library provenance
# Working directory research/R with BAP1_BINS pointing to the 02b grids
# Rscript 29_contacts/section_29z12_locus_profiles.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
source("29_polycomb/landmark_signals.R")
source("24_offsets/early_heights.R")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
keys <- fread("02_chromatin_signals/tables/track_hashes.tsv")
height_map <- readRDS("24_offsets/tables/identity/height_map.rds")
changed <- fread("24_offsets/tables/identity/repeat_tracks.tsv")[different>0]
masks <- readRDS("29_coding/tables/masks.rds")
width <- 1000L

# 29z12.1  Keep exact summit windows distinct from local profile tiles ----
# Each centered window includes its central base. The P7 summaries
# here span full clusters including short gaps between fragments.
tiles <- data.table(start=seq.int(limits[1],limits[2]-width,by=width),region="tile")
tiles[,end:=start+width]
named <- rbindlist(lapply(names(centers),function(name) {
  radius <- c(500L,2000L)
  data.table(start=centers[[name]]-radius,region=paste(name,radius,sep="_"),end=centers[[name]]+radius+1L)
}))
coordinates <- rbindlist(list(tiles,named,p7_regions[,.(region,start,end)],
    gene_regions[,.(region=paste0(name,"_gene"),start,end)],extra_regions),use.names=TRUE)
coordinates[,chrom:=zic_chr]
coordinates[,center:=(start+end)%/%2L]
setcolorder(coordinates,c("chrom","start","region","end","center"))
coordinates <- cbind(coordinates,overlap_flags(coordinates,masks))
stopifnot(min(coordinates$start)==limits[1],max(coordinates$end)==limits[2],
          !anyDuplicated(coordinates[region!="tile",region]))
print(coordinates[region %in% c("PeakA_2000","PeakB_2000","P7_90698","P7_91957")])

# 29z12.2  Average on the same CpG support across all sixteen pools ----
# Uncovered regions have no modification estimate. Retain their
# reference-site denominator as well as the number of shared CpGs.
site <- read_sites(zic_chr)
dna <- as.data.table(common_cpg_means(site,coordinates$start,coordinates$end))
stopifnot(all(rowSums(is.na(dna[,..dna_fields]))==length(dna_fields)*(dna$ncg==0L)))
print(dna[,.(intervals=.N,reference=sum(nref),shared=sum(ncg)),by=.(empty=ncg==0L)])

# 29z12.3  Weight every 50 bp height by the actual bases of overlap ----
# Read only the profile interval. Verify each regenerated grid against
# its 02b metadata and the identity of the incoming BigWig.
inputs <- keys[match(catalog$track,track)]
stopifnot(identical(inputs$track,catalog$track),!anyDuplicated(inputs$track))
h5py <- reticulate::import("h5py",convert=FALSE)
builtins <- reticulate::import_builtins(convert=FALSE)
bounds <- builtins$slice(limits[1]%/%50L,limits[2]%/%50L)
locus_heights <- function(id) {
  info <- readRDS(file.path(bins,paste0(id,".rds")))
  stopifnot(all(info$qc$track==id),info$source==inputs[track==id,sha256])
  file <- h5py$File(file.path(bins,paste0(id,".h5")),"r")
  on.exit(file$close())
  y <- array_from_file(file[[zic_chr]]$`__getitem__`(bounds))
  stopifnot(length(y)==diff(limits)%/%50L,all(is.finite(y)),min(y)>=0)
  y
}
measure <- function(v) signal_mean(v,coordinates$start-limits[1],coordinates$end-limits[1])
signals <- alternate <- list()
for (id in inputs$track) {
  values <- locus_heights(id)
  signals[[id]] <- measure(values)
  # The early H2A.Z alternatives require repeating the scaling before
  # averaging. Keep those heights apart from the recorded ones.
  for (label in changed[track==id,version]) {
    adjusted <- early_heights(values,id,label,height_map)
    alternate[[paste(label,id,sep="_")]] <- measure(adjusted)
  }
}
fwrite(inputs,file.path(zic_root,"zic_signal_sources.tsv"),sep="\t")
raw <- cbind(coordinates,dna[,.(nref,ncg)],as.data.table(signals),dna[,..dna_fields])
saveRDS(raw,file.path(zic_root,"zic_tracks.rds"))
saveRDS(as.data.table(alternate),file.path(zic_root,"zic_recalibrated.rds"))

# 29z12.4  Compare the independent centered windows to the pooled 03b panels ----
# Chromatin and DNA were stored to single precision in those panels.
# Keep the locus extraction at its native precision for the named tests.
common <- as.data.table(read_panel("ub","local"))
from_panel <- common[match(c(1912L,2858L),row)]
from_locus <- raw[match(c("PeakA_2000","PeakB_2000"),region)]
fields <- c(inputs$track,dna_fields)
stopifnot(all(from_locus$start==from_panel$start),all(from_locus$end==from_panel$end))
difference <- as.matrix(from_locus[,..fields])-as.matrix(from_panel[,..fields])
print(apply(abs(difference),1,max))
stopifnot(all(abs(difference)<=1e-6+2e-6*abs(as.matrix(from_panel[,..fields]))))
profile <- cbind(raw[,1:10,with=FALSE],mark_means(raw),dna_means(raw))
print(profile[region %in% c("PeakA_2000","PeakB_2000","P7_90698","P7_91957"),
              .(region,ncg,me3_d,ub_d,ac_d,ring_d,k36me2_d,sum_d)])
saveRDS(profile,file.path(zic_root,"zic_profiles.rds"))
for (stage in c("P13","adult")) {
  compartments <- fread(file.path("03_regions/tables",paste0(stage,"_pc1.tsv.gz")),na.strings="NA")
  observed <- compartments[chrom==zic_chr & start>=limits[1] & end<=limits[2]]
  write_precise(observed,file.path(zic_root,paste0("zic_pc1_",stage,".tsv")))
}
cat(sprintf("Saved %d intervals, %d individual tracks and %d DNA fractions per interval in %s\n",
            nrow(raw),nrow(inputs),length(dna_fields),zic_root))
