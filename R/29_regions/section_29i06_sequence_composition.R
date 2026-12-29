# 29_regions/section_29i06_sequence_composition.R
# Are normal developmental profiles sensitive to GC or CpG density near the summit?
# Unit    a usable 1 kb tile in the center or one of the two outer flanks
# Inputs  29i03 tile coordinates and eligibility, mm10 FASTA, 29c04 masks and 29j01 primary sites
# Outputs 29_regions/tables/ sequence composition and complete tile-level GC and CG values
# From research/R in mariner_env run
# Rscript 29_regions/section_29i06_sequence_composition.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_measurements.R")
out <- regional_root
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
masks <- readRDS("29_coding/tables/masks.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
d <- joint_sites()
zones <- c("center","outer")

# 29i06.1  Define the exact complete 1 kb intervals used for each site ----
# The center has five tiles. The outer region pools up to forty
# usable tiles per side, weighted by their measured tile count.
site_tiles <- function(centers,zone,n) {
  offsets <- unlist(lapply(sides_for(zone),function(side) {
    bounds <- tile_offsets(zone,side)
    seq.int(bounds[1L],bounds[2L]-1L)
  }))
  index <- outer(centers,offsets,"+")+1L
  index[index<=0L | index>n] <- NA_integer_
  index
}

# 29i06.2  Assign a CpG to the tile containing its C ----
# Fetch one extra base on the right to include a CpG spanning
# the tile boundary. Only the original 1,000 bases enter GC
# fraction. A masked tile contributes to neither numerator.
sequence_counts <- function(chr) {
  length <- bp[[chr]]
  x <- d[chrom==chr]
  n <- ceiling(length/1000L)
  positions <- setNames(lapply(zones,function(zone)site_tiles(x$center%/%1000L,zone,n)),zones)
  present <- sort(unique(unlist(positions)))
  tile <- data.table(chrom=chr,index=present,start=(present-1L)*1000L,end=present*1000L)
  use <- clear_of_masks(tile,masks) & tile$end<=length
  eligible <- tile[use]
  regions <- GenomicRanges::GRanges(chr,IRanges::IRanges(eligible$start+1L,pmin(eligible$end+1L,length)))
  seq <- Rsamtools::scanFa(genome,param=regions)
  cg <- Biostrings::vcountPattern("CG",seq,fixed=TRUE)
  gc <- as.integer(Biostrings::letterFrequency(Biostrings::subseq(seq,end=1000L),"GC"))
  earlier <- read_tiles(chr)$nref
  if (any(cg!=earlier[eligible$index])) stop("CpG mismatch at ",chr,":",eligible$start[which(cg!=earlier[eligible$index])[1L]])
  tile[,valid:=use]
  tile[use,c("gc_bases","cpg"):=list(gc,cg)]

  # 29i06.3  Compute separate GC fraction and CpGs per measured kb ----
  combined <- x[,.(landmark,chrom,center)]
  for (zone in zones) {
    indices <- positions[[zone]]
    index <- matrix(match(indices,eligible$index),nrow=nrow(x))
    nt <- rowSums(!is.na(index))
    sum_gc <- rowSums(matrix(gc[index],nrow=nrow(x)),na.rm=TRUE)
    sum_cg <- rowSums(matrix(cg[index],nrow=nrow(x)),na.rm=TRUE)
    combined[,(paste0(zone,c("_gc","_cpg","_tiles"))):=
       list(sum_gc/pmax(nt,1)/1000,sum_cg/pmax(nt,1),nt)]
  }
  cat(chr,nrow(eligible),"unique usable tiles\n")
  list(counts=tile,combined=combined)
}
pieces <- parallel::mclapply(autos,sequence_counts,mc.cores=workers)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(autos[bad[1]]," ",pieces[[bad[1]]])
raw <- rbindlist(lapply(pieces,"[[","counts"))
combined <- rbindlist(lapply(pieces,"[[","combined"))
combined <- combined[match(d$landmark,landmark)]
stopifnot(identical(combined$landmark,d$landmark),all(combined$center_tiles==5L),all(combined$outer_tiles>=56L))
print(combined[1:4])
write_precise(raw,file.path(out,"sequence_tiles.tsv.gz"))
write_precise(combined,file.path(out,"sequence_composition.tsv.gz"))
cat("Saved",nrow(combined),"center and outer sequence summaries in",out,"\n")
