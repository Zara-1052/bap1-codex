# 29_takei/section_29t10_lab_tiles.R
# How can a 200 kb image region be compared with sequencing tracks?
# Unit    A targeted 1 kb tile and a 200 kb region, separately by sample.
# Inputs  29t01 probes, 03b laboratory tiles, 29f02 public tiles, 29c04
#         masks, 27f hidden runs, 04a full reference and 29t timing tracks.
# Outputs 29_takei/tables/transfer/ target tile decisions, region support,
#         sample means and provenance for every autosome.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t10_lab_tiles.R

library(data.table)
setDTthreads(1L)
source("29_takei/probe_coverage.R")
out <- transfer
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins <- readRDS(file.path(takei_root,"bins.rds"))[autosome==TRUE]
loci <- readRDS(file.path(takei_root,"loci.rds"))[in_medians==TRUE]
masks <- readRDS("29_coding/tables/masks.rds")
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
mask_dir <- "27_esc/tables/regions/hidden"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
minimum <- 150L

# 29t10.1  Identify the libraries and probes before filtering ----
# The H3K27me3 track order differs between the lab files and the
# public sample order. Recover the verified order from 29i and 29s.
panels <- takei_tracks()
laboratory <- unlist(panels,use.names=FALSE)
stopifnot(!anyDuplicated(laboratory),!anyDuplicated(bins$bin_id))
print(panels)
print(public_pairs)
first_region <- bins$bin_id[1L]
example <- target_tiles(bins[bin_id==first_region],loci[bin_id==first_region])
print(example[,.(first_tile=min(tile),last_tile=max(tile),n=.N),by=locus])
track_order <- rbindlist(lapply(names(panels),function(tag) {
  fields <- panels[[tag]]
  data.table(label=tag,track=fields,condition=rep(c("ctrl","mut"),each=length(fields)/2L),
             index=rep(seq_len(length(fields)/2L),2L))
}))
write_precise(track_order,file.path(out,"laboratory_tracks.tsv"))

# 29t10.2  Combine only the measured portions of each image region ----
# Start from targeted tiles, removing a tile touched by any original
# shared artifact or assembly-gap mask. Retain incomplete bins for
# inspection. Eligibility later requires all eight probes and 150 tiles.
measure_probes <- function(chr) {
  region <- bins[chrom==chr]
  probes <- loci[chrom==chr]
  grid <- target_tiles(region,probes)
  tiles <- as.data.table(read_tiles(chr))
  stopifnot(nrow(tiles)==ceiling(bp[[chr]]/1000),all(tiles$start==(seq_len(nrow(tiles))-1L)*1000L))
  allowed <- clear_of_masks(tiles,masks) & tiles$end-tiles$start==1000L
  grid[,clean:=allowed[tile+1L]]
  if (anyNA(grid$clean)) stop("Out-of-range probe on ",chr)
  keep <- grid[clean==TRUE]
  which_tile <- keep$tile+1L
  valid <- tiles[which_tile,.(chrom,start,end,nref)]
  seq <- tile_composition(chr,valid,fasta,mask_dir)
  n <- tabulate(keep$bin,nrow(region))
  composition <- rowsum(as.matrix(seq),keep$bin,reorder=FALSE)
  coverage <- matrix(0,nrow(region),3L,dimnames=list(NULL,names(seq)))
  coverage[as.integer(rownames(composition)),] <- composition
  region[,clean_tiles:=n]
  region[,mask_bp:=coverage[,"mask_bp"]]
  region[,cg:=coverage[,"cg"]]
  region[,gc_bp:=coverage[,"gc_bp"]]
  region[,exposure:=clean_tiles/200]
  region[,eligible:=complete & clean_tiles>=minimum]
  usable <- ifelse(n>0L,1000*n,NA_real_)
  region[,hidden:=mask_bp/usable]
  region[,gc:=gc_bp/usable]
  region[,cg_rate:=cg/usable]
  public <- public_values(chr)
  values <- cbind(as.matrix(tiles[,..laboratory]),public)
  stopifnot(all(is.finite(values)),min(values)>=0)
  means <- probe_means(values[which_tile,,drop=FALSE],keep$bin,n)
  result <- cbind(region[,.(bin_id,chrom,start,end,clean_tiles,eligible)],as.data.table(means))

  # 29t10.3  Query five complete regions from their boundaries alone ----
  # No nominal 200 kb rectangle may silently fill in a missing probe.
  complete <- which(region$complete & n>0L)
  checks <- complete[floor(seq(0,length(complete)-1,length.out=5L))+1L]
  max_diff <- 0
  for (j in checks) {
    direct <- which(allowed & tiles$start>=region$start[j] & tiles$end<=region$end[j])
    ids <- which_tile[keep$bin==j]
    stopifnot(setequal(ids,direct),length(ids)==length(direct))
    difference <- max(abs(means[j,]-colMeans(values[direct,,drop=FALSE])))
    max_diff <- max(max_diff,difference)
    stopifnot(difference<=1e-7)
  }
  # Keep one row per targeted kb, including those lost to the masks.
  grid[,bin_id:=region$bin_id[bin]]
  grid[,bin:=NULL]
  grid[clean==TRUE,c("gc_bp","cg","mask_bp"):=seq]
  saveRDS(grid,file.path(out,paste0(chr,"_tiles.rds")))
  file <- file.path("03_regions/tiles",paste0(chr,".rds"))
  audit <- data.table(chrom=chr,path=file,sha256=fingerprint(file),n=nrow(region),
        targeted=nrow(grid),retained=nrow(keep),used=sum(region$eligible),direct=length(checks),
        maximum_difference=max_diff)
  cat(chr,nrow(region),"bins,",sum(n),"measured kb,",sum(region$eligible),"eligible regions\n")
  list(coverage=region,means=result,audit=audit)
}
measurements <- parallel::mclapply(autos,measure_probes,mc.cores=workers)
failed <- which(!vapply(measurements,is.list,TRUE))
if (length(failed)) stop("Measurement failed on ",autos[failed[1L]]," ",measurements[[failed[1L]]])
regions <- rbindlist(lapply(measurements,"[[","coverage"))
samples <- rbindlist(lapply(measurements,"[[","means"))
receipts <- rbindlist(lapply(measurements,"[[","audit"))
stopifnot(identical(regions$bin_id,samples$bin_id),setequal(regions$bin_id,bins$bin_id))
print(regions[,.(n=.N,tiles=sum(clean_tiles)),by=.(complete,eligible)])
write_precise(receipts,file.path(out,"input_tiles.tsv"))
saveRDS(regions,file.path(out,"probe_support.rds"))
saveRDS(samples,file.path(out,"laboratory_samples.rds"))
cat("Saved",nrow(regions),"region measurements across",ncol(samples)-6L,"tracks in",out,"\n")
