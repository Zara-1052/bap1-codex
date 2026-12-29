# 29_regions/section_29i03_regional_tiles.R
# Which matched 1 kb tiles can compare public development and laboratory genotype effects?
# Unit    a summit, distance range and side with one mean per individual track
# Inputs  29b1–2 eligible H2AK119ub sites, 29f02 public arrays, 03b laboratory tiles, 29c04 masks
# Outputs 29_regions/tables/ 20476 summit coordinates, 19 regional matrices, per-track reference medians and validity
# From research/R in mariner_env run
# Rscript 29_regions/section_29i03_regional_tiles.R

library(data.table)
setDTthreads(1L)
source("29_regions/tile_sources.R")
out <- regional_root
grid_dir <- file.path(out,"grid")
dir.create(grid_dir,showWarnings=FALSE,recursive=TRUE)
masks <- readRDS("29_coding/tables/masks.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29i03.1  Keep an explicit row mapping for the broader summit panel ----
# The eligible gains and all remaining control-acetylated windows
# share the same 1 kb grid. Coordinates are the original summits.
# Tile zero is the one containing the summit, anchored at x = 0.
sites <- landmark_set("ub","local","all")[direction=="gain" | epi_ac,
                       .(landmark,chrom,center,held,direction,epi_ac,epi_me3)]
sites[,tile:=center%/%1000L]
stopifnot(!anyDuplicated(sites$landmark),nrow(sites)==20476L)
print(sites[,.N,by=.(direction,epi_ac)])
print(ranges)
print(public_pairs)
write_precise(sites,file.path(out,"regional_grid.tsv.gz"))
write_precise(public_pairs,file.path(out,"public_ip_input.tsv"))

# 29i03.2  Select clean five-tile blocks across the chromosome ----
# A chromosome-specific reference median uses all complete 5 kb
# blocks starting on the 5 kb grid. It is computed separately for
# every IP and input, independently of the summit selection.
public_medians <- function(raw,valid,chr) {
  n <- (nrow(raw)%/%5L)*5L
  keep <- colSums(matrix(valid[seq_len(n)],nrow=5L))==5L
  windows <- vapply(seq_len(ncol(raw)),function(k) {
    x <- matrix(raw[seq_len(n),k],nrow=5L)
    ((x[1L,]+x[2L,]+x[3L,]+x[4L,]+x[5L,])/5)[keep]
  },numeric(sum(keep)))
  center <- apply(windows,2L,median)
  stopifnot(all(center>0))
  data.table(chrom=chr,gsm=colnames(raw),median=center,n_bins=nrow(windows))
}

# 29i03.3  Measure the left and right sides separately ----
# A 1, 2 or 5 tile span needs complete support. In spans of eight
# or more, retain a validity flag only at 70 percent or more. Keep
# invalid averages and tile counts visible, including empty windows.
regional_average <- function(prefix,values,centers,offsets) {
  n <- nrow(values)
  first <- pmax(0L,pmin(n,centers+offsets[1L]))
  after <- pmax(0L,pmin(n,centers+offsets[2L]))
  total <- prefix[after+1L,,drop=FALSE]-prefix[first+1L,,drop=FALSE]
  tested <- floor(seq(0L,length(first)-1L,length.out=min(length(first),7L)))+1L
  differences <- vapply(tested,function(i) {
    rows <- first[i]+seq_len(after[i]-first[i])
    actual <- colSums(values[rows,,drop=FALSE])
    gap <- abs(actual-total[i,])
    if (any(gap>1e-5+1e-5*abs(total[i,]))) stop("Direct tile sum disagrees at index ",i)
    max(gap)
  },0)
  available <- as.integer(total[,1L])
  width <- diff(offsets)
  valid <- available>=width*ifelse(width>=8L,.7,1)
  average <- total[,-1L,drop=FALSE]/pmax(available,1L)
  stopifnot(min(average)>-1e-6)
  list(value=float32(average),valid=valid,available=available,checked=length(tested),max_gap=max(differences))
}

# 29i03.4  Join all assays within one chromosome before measuring windows ----
# Read each public run from its exact retained or reconstructed tile
# archive. Both public and laboratory measurements use this same mask.
measure_chromosome <- function(chr) {
  i <- which(sites$chrom==chr)
  positions <- sites$tile[i]
  tiles <- as.data.table(read_tiles(chr))
  n <- nrow(tiles)
  stopifnot(all(tiles$start==(seq_len(n)-1L)*1000L),n==ceiling(bp[[chr]]/1000))
  valid <- clear_of_masks(tiles,masks) & tiles$end-tiles$start==1000L
  public <- public_values(chr)
  reference <- public_medians(public,valid,chr)
  combined <- cbind(public,as.matrix(tiles[,..lab_tracks]))
  stopifnot(all(is.finite(combined)),min(combined)>=0)
  combined[!valid,] <- 0
  values <- cbind(available=as.numeric(valid),combined)
  prefix <- tile_prefix(values)
  colnames(prefix) <- colnames(values)
  records <- summary <- diagnostics <- list()
  for (zone in ranges$region) {
    for (side in sides_for(zone)) {
      offsets <- tile_offsets(zone,side)
      x <- regional_average(prefix,values,positions,offsets)
      name <- paste(zone,side,sep="_")
      labels <- data.table(row=i-1L,range=zone,side=side,tiles=x$available,valid=x$valid)
      records[[name]] <- cbind(labels,as.data.table(x$value))
      summary[[name]] <- data.table(chrom=chr,where=side,region=zone,n=length(i),
           valid=sum(x$valid),windows=diff(offsets))
      diagnostics[[name]] <- data.table(chrom=chr,where=side,region=zone,n=x$checked,error=x$max_gap)
    }
  }
  data <- rbindlist(records)
  filename <- paste0(chr,".rds")
  path <- file.path(grid_dir,filename)
  saveRDS(data,path)
  cat(chr,nrow(data),"summit-region rows,",ncol(data)-5L,"measurements each\n")
  list(summary=rbindlist(summary),reference=reference,diagnostics=rbindlist(diagnostics),
       receipt=data.table(chrom=chr,path=filename,rows=nrow(data),bytes=file.size(path),sha256=fingerprint(path)))
}
order <- sort(autos,method="radix")
results <- parallel::mclapply(order,measure_chromosome,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(order[bad[1]]," ",results[[bad[1]]])
write_precise(rbindlist(lapply(results,"[[","reference")),file.path(out,"regional_reference.tsv"))
write_precise(rbindlist(lapply(results,"[[","summary")),file.path(out,"regional_grid_coverage.tsv"))
write_precise(rbindlist(lapply(results,"[[","receipt")),file.path(out,"regional_grid_files.tsv"))
write_precise(rbindlist(lapply(results,"[[","diagnostics")),file.path(out,"direct_region_sums.tsv"))
cat("Saved separate side and region measurements under",grid_dir,"\n")
