# 29_reference/section_29f04_normal_me3.R
# Was a site already marked in normally developing granule cells?
# Unit    an eligible summit or TSS and a matched public H3K27me3 IP and input at P7, P12 or P21
# Inputs  29b1 eligible sites, 29f01 IP–input pairs, 29f02 public tiles and 29c04 masks
# Outputs 29_reference/tables/external_me3.rds, matlik_reference.tsv and counts for both flanking sides
# From research/R in mariner_env run
# Rscript 29_reference/section_29f04_normal_me3.R

library(data.table)
setDTthreads(1L)
source("29_reference/chip_sources.R")
source("29_polycomb/anchor_regions.R")
source("29_polycomb/flank_tiles.R")
out <- public_root
recomputed <- fread(file.path(out,"chip_tiles.tsv"))[original==TRUE,gsm]
pairs <- fread(file.path(out,"matlik_pairs.tsv"),colClasses=list(character="rep"))
tracks <- fread(file.path(out,"matlik_manifest.tsv"))
masks <- readRDS("29_coding/tables/masks.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
sites <- rbindlist(lapply(c("ub","ac","atac","genes"),function(mark) {
  x <- readRDS(file.path("29_polycomb/tables/landmarks",paste0(mark,"_anchor.rds")))
  x[eligible==TRUE,.(landmark,chrom,center,eligible)]
}))
stopifnot(!anyDuplicated(sites$landmark))
print(sites[,.N,by=chrom])

# 29f04.1  Define complete 5 kb reference windows on one chromosome ----
# An IP and its matched input each use their own chromosome median.
# The local window consists of five consecutive tiles, with the summit
# in the central tile. Both flanks need at least 28 usable tiles.
reference_windows <- function(chr) {
  d <- sites[chrom==chr]
  n <- ceiling(bp[[chr]]/1000L)
  levels <- vapply(tracks$gsm,chip_tiles,numeric(n),chr=chr,rebuilt=recomputed)
  start <- (seq_len(n)-1L)*1000L
  intervals <- data.table(chrom=chr,start,end=start+1000L)
  valid <- clear_of_masks(intervals,masks) & intervals$end<=bp[[chr]]
  prefix <- tile_prefix(cbind(levels,tiles=1)*valid)
  colnames(prefix) <- c(tracks$gsm,"tiles")
  average <- function(left,after) {
    values <- prefix[pmax(0,pmin(n,after))+1L,,drop=FALSE]-prefix[pmax(0,pmin(n,left))+1L,,drop=FALSE]
    k <- values[,"tiles"]
    list(n=k,mean=values[,tracks$gsm,drop=FALSE]/pmax(1,k))
  }
  begin <- seq(0L,n-1L,by=5L)
  broad <- average(begin,begin+5L)
  reference <- broad$mean[broad$n==5L,,drop=FALSE]
  center <- d$center%/%1000L
  local <- average(center-2L,center+3L)
  left <- average(center-50L,center-10L)
  right <- average(center+11L,center+51L)
  flank <- (left$mean*left$n+right$mean*right$n)/pmax(left$n+right$n,1)
  support <- d[,.(landmark,chrom,center)]
  support[,c("local","left","right"):=list(local$n,left$n,right$n)]
  d[,c("clean5","cleanF"):=list(local$n==5L,pmin(left$n,right$n)>=28L)]
  list(d=d,reference=reference,local=local$mean,flank=flank,support=support)
}

# 29f04.2  Rank against complete windows on the same chromosome ----
# Each IP and each matched control receives the same 0.1 offset AFTER
# division by the corresponding median. A tied reference value is
# counted as less than or equal. Keep a second rank using IP alone.
public_profile <- function(chr) {
  m <- reference_windows(chr)
  d <- m$d
  z <- m$reference
  logs <- list()
  np <- reticulate::import("numpy",convert=FALSE)
  # The elementary log2 used in the release preserves exact rank ties.
  logged <- function(x) array_from_file(np$log2(np$array(x)))
  for (i in seq_len(nrow(pairs))) {
    ip <- pairs$ip[i]
    input <- pairs$input_gsm[i]
    id <- paste(pairs$stage[i],pairs$rep[i],sep="_")
    a <- median(z[,ip])
    b <- median(z[,input])
    stopifnot(a>0,b>0)
    enrichment <- function(x) logged(x[,ip]/a+.1)-logged(x[,input]/b+.1)
    background <- enrichment(z)
    signal <- enrichment(m$local)
    percentile <- findInterval(signal,sort(background))/nrow(z)
    raw_rank <- findInterval(m$local[,ip],sort(z[,ip]))/nrow(z)
    values <- list(IP=m$local[,ip],input=m$local[,input],L=signal,range=percentile,
                   IP_range=raw_rank,flank=enrichment(m$flank))
    for (key in names(values)) {
      good <- if (key=="flank") d$cleanF else d$clean5
      d[,(paste(id,key,sep="_")):=fifelse(good,values[[key]],NA_real_)]
    }
    logs[[i]] <- data.table(chrom=chr,label=id,ip,input_gsm=input,ref_n=nrow(z),med_ip=a,med_input=b,
       median_l=median(background),p90_l=quantile(background,.90),p99_l=quantile(background,.99),
       covered=sum(d$clean5))
  }
  cat(chr,nrow(d),"sites and",nrow(z),"complete 5 kb reference windows\n")
  list(data=d,summary=rbindlist(logs),support=m$support)
}

# 29f04.3  Keep each IP and also count a shared input as a single group ----
# The paired summary gives the first two IPs together the same weight
# as one later IP. Neither summary implies independent biological replication.
chromosomes <- sort(unique(sites$chrom),method="radix")
pieces <- parallel::mclapply(chromosomes,public_profile,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(chromosomes[bad[1]]," ",pieces[[bad[1]]])
signal <- rbindlist(lapply(pieces,"[[","data"))
for (age in c("P7","P12","P21")) {
  p <- pairs[stage==age]
  stopifnot(p$input_gsm[1]==p$input_gsm[2],!anyDuplicated(p$input_gsm[-1L]))
  for (measure in c("IP","input","L","range","IP_range","flank")) {
    name <- paste(age,measure,sep="_")
    cols <- paste(age,p$rep,measure,sep="_")
    x <- signal[,..cols]
    signal[,(name):=Reduce("+",x)/ncol(x)]
    signal[,(paste0(name,"_pair")):=((x[[1]]+x[[2]])/2+Reduce("+",x[,3:ncol(x),with=FALSE]))/(ncol(x)-1L)]
  }
}
print(signal[1:4,.(landmark,P7_range,P7_range_pair,P12_range,P21_range)])
print(signal[,.(n=.N,local=sum(clean5),flank=sum(cleanF))])
saveRDS(signal,file.path(out,"external_me3.rds"))
write_precise(rbindlist(lapply(pieces,"[[","summary")),file.path(out,"matlik_reference.tsv"))
write_precise(rbindlist(lapply(pieces,"[[","support")),file.path(out,"reference_support.tsv.gz"))
cat("Saved public me3 measurements and ranking populations under",out,"\n")
