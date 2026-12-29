# 29_methyl/section_29mr16_flank_tiles.R
# Which 1 kb tiles, libraries and compartment bins describe the regions around each summit?
# Unit    a summit by signed 1 kb offset, allowing repeated use of a tile at nearby summits
# Inputs  29l3 center positions, 29c04 and 27f masks, 03a PC1 bins, 03b track tiles and 29i03 regional grid
# Outputs 29_methyl/tables/ flank_tracks.tsv, flank_tiles_3_10.rds, flank_coverage.tsv and pooled_band_inputs.rds
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr16_flank_tiles.R

library(data.table)
setDTthreads(1L)
source("29_methyl/flank_profiles.R")
out <- "29_methyl/tables"
d <- readRDS("29_polycomb/tables/rebalance/d.rds")
masks <- readRDS("29_coding/tables/masks.rds")
metadata <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
track_sheet <- metadata[match(flank_columns,track)]
stopifnot(identical(track_sheet$track,flank_columns))
write_precise(track_sheet,file.path(out,"flank_tracks.tsv"))
print(track_sheet[,.N,by=.(mark,stage,role)])
offsets <- c(-50:-3,3:50)

# 29mr16.1  Anchor each offset at the tile containing the summit ----
# Use the full [start,end) of the surrounding 1 kb tile. Test
# Cre and other artifacts separately from assembly gaps. Hidden
# bases in the historical mapping index are a separate exposure.
index <- rep(seq_len(nrow(d)),each=length(offsets))
tiles <- data.table(rowid=index-1L,offset=rep(offsets,nrow(d)),landmark=d$landmark[index],chrom=d$chrom[index])
tiles[,start:=(d$center[index]%/%1000L+offset)*1000L]
tiles[,end:=start+1000L]
tiles[,pc_start:=(start%/%25000L)*25000L]
tiles[,pc_end:=pc_start+25000L]
tiles[,band:=ifelse(abs(offset)<=10L,"near","outer")]
tiles[,side:=ifelse(offset<0L,"left","right")]
stopifnot(min(tiles$start)>=0L,all(tiles$end<=bp[tiles$chrom]))
valid <- overlap_flags(tiles,masks)
tiles[,c("artifact","cre"):=valid[,.(artifact,cre)]]
tiles[,gap:=touching(tiles,masks$gap)>0L]
tiles[,valid:=!artifact & !cre & !gap]
print(tiles[1:3])

# 29mr16.2  Retrieve the native values even for invalid tiles ----
signal <- matrix(NA_real_,nrow(tiles),length(flank_columns),dimnames=list(NULL,flank_columns))
tiles[,hidden_bp:=0L]
for (chr in autos) {
  mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
  z <- as.data.table(read_tiles(chr))
  i <- which(tiles$chrom==chr)
  j <- tiles$start[i]%/%1000L+1L
  stopifnot(all(z$chrom[j]==chr),all(z$start[j]==tiles$start[i]),all(z$end[j]==tiles$end[i]))
  signal[i,] <- as.matrix(z[j,..flank_columns])
  hidden <- hidden_bases(mask,tiles$start[i],tiles$end[i])
  tiles[i,hidden_bp:=as.integer(hidden)]
  cat(chr,length(i),"tile memberships\n")
}
stopifnot(all(is.finite(signal)),min(signal)>=0)

# 29mr16.3  Each tile inherits one original 25 kb PC1 value ----
# Keep repeated values within a bin. Only clean bins with all
# six observations contribute to a regional mean, and only
# where the tile itself passes the historical validity rule.
for (age in c("adult","P13")) {
  tag <- if (age=="adult") "pc" else "e_pc"
  p <- fread(file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz")),dec=".")
  stopifnot(!anyDuplicated(p,by=c("chrom","start")))
  j <- p[tiles,on=c("chrom","start"="pc_start"),which=TRUE]
  values <- p[j,..pc_labels]
  ok <- !is.na(j) & p$clean[j] & complete.cases(values)
  tiles[,(paste0(tag,"_available")):=ok]
  tiles[,(paste0(tag,"_",pc_labels)):=values]
  center <- d[,.(chrom,start=(center%/%25000L)*25000L)]
  check <- p[clean==TRUE][center,on=c("chrom","start")]
  for (k in 1:3) {
    a <- d[[paste0(tag,c("_c","_m","_d")[k])]]
    b <- check[[c("wt","mutant","delta")[k]]]
    stopifnot(all(is.na(a)==is.na(b)),max(abs(a-b),na.rm=TRUE)<1e-8)
  }
}
near <- which(tiles$band=="near")
saveRDS(cbind(tiles[near],as.data.table(signal[near,])),file.path(out,"flank_tiles_3_10.rds"))
coverage <- tiles[,.(tiles=.N,valid=sum(valid),masked_bases=sum(hidden_bp),eligible_pc=sum(valid & pc_available),
                  eligible_early_pc=sum(valid & e_pc_available)),by=.(band,side)]
write_precise(coverage,file.path(out,"flank_coverage.tsv"))
print(coverage)

# 29mr16.4  Average the native observations before any transformation ----
# Compute pooled values from all available positions across
# both sides. Averaging two side means gives a different answer
# when the number of retained tiles differs.
regional <- region_data(d,lab_tracks,c("near","outer"))
results <- list()
for (region in c("near","outer")) for (label in c("left","right","both")) {
  take <- which(tiles$band==region & (label=="both" | tiles$side==label))
  z <- tiles[take]
  n <- nrow(z)%/%nrow(d)
  stopifnot(all(z$rowid==rep(seq_len(nrow(d))-1L,each=n)))
  measured <- valid_average(signal[take,],z$valid,z$rowid)
  values <- measured$value
  start <- end <- rep(NA_integer_,nrow(d))
  if (label!="both") {
    first <- seq(1L,nrow(z),by=n)
    start <- z$start[first]
    end <- z$end[first+n-1L]
    bounds <- tile_offsets(region,label)
    stopifnot(all(start==(d$center%/%1000L+bounds[1L])*1000L),
              all(end==(d$center%/%1000L+bounds[2L])*1000L))
    comparison <- regional[[region]][[label]]
    stopifnot(all(measured$n==comparison$tiles),all((measured$n>=.7*n)==comparison$valid))
    i <- which(measured$n>0L)
    gap <- abs(values[i,lab_tracks]-comparison$value[i,])
    stopifnot(all(gap<=1e-6+1e-5*abs(comparison$value[i,])))
  }
  flag <- rowsum(as.matrix(z[,.(hidden_bp,artifact=1L*artifact,cre=1L*cre,gap=1L*gap)]),z$rowid,reorder=FALSE)
  meta <- data.table(landmark=d$landmark,chrom=d$chrom,center=d$center,region=region,side=label,
      expected_tiles=n,valid_tiles=measured$n,complete=measured$n==n,start=start,end=end)
  meta <- cbind(meta,as.data.table(flag),hidden_fraction=flag[,"hidden_bp"]/(n*1000))
  for (tag in c("pc","e_pc")) {
    fields <- paste0(tag,"_",pc_labels)
    good <- z$valid & z[[paste0(tag,"_available")]]
    pc <- valid_average(as.matrix(z[,..fields]),good,z$rowid)
    meta[,(paste0(tag,c("_tiles","_complete"))):=list(pc$n,pc$n==n)]
    meta[,(fields):=as.data.table(pc$value)]
  }
  results[[region]][[label]] <- list(meta=meta,values=values)
}
saveRDS(results,file.path(out,"pooled_band_inputs.rds"))
cat("Saved",nrow(tiles),"memberships and",length(flank_columns),"individual tracks in",out,"\n")
