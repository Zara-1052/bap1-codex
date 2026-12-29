# 29_sides/section_29s09_dna_and_variant.R
# Which common CpGs and adult H2A.Z measurements are available on both sides?
# Unit    one complete side interval with 16 pools of paired 5mCG and 5hmCG fractions and ten H2A.Z tracks
# Inputs  29s01 loci, 01 common CpG measurements, 03b tiles and 20a variant metadata
# Outputs 29_sides/tables/ side_dna samples and measurements, H2A.Z library key and direct site checks
# From research/R in mariner_env run
# Rscript 29_sides/section_29s09_dna_and_variant.R

library(data.table)
setDTthreads(1L)
source("29_sides/flank_panels.R")
out <- side_root
d <- side_key()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
samples <- fread("01_measurements/tables/evoc_samples.tsv",select=c("sample_id","batch","sex","condition","stage"))
variant <- c(track_key("adult","z","ctrl"),track_key("adult","z","mut"))
runs <- fread("20_fragments/tables/local_bams.tsv")[mark=="z",.(track,condition=gt,flowcell_lane)]
runs <- runs[match(variant,track)]
stopifnot(identical(samples$sample_id,dna_key$sample_id),all(table(samples$stage)==8L),
          length(variant)==10L,identical(variant,runs$track),identical(runs$condition,rep(c("ctrl","mut"),each=5L)))
print(samples)
print(runs[, .N,by=.(flowcell_lane,condition)])
write_precise(samples,file.path(out,"side_dna_samples.tsv"))
write_precise(runs,file.path(out,"variant_runs.tsv"))

# 29s09.1  Reconstruct a common-CpG numerator before pooling tiles ----
# Each tile carries the mean across CpGs observed in every library.
# Its denominator must be restored before adjacent tiles are pooled.
# H2A.Z carries no such denominator. Give each 1 kb tile equal weight.
measure_flanks <- function(chr) {
  x <- d[chrom==chr]
  tile <- as.data.table(read_tiles(chr))
  rates <- as.matrix(tile[,..dna_fields])
  stopifnot(all(tile$start==(seq_len(nrow(tile))-1L)*1000L),
            all((rowSums(is.finite(rates))==32L)==(tile$ncg>0)))
  rates[tile$ncg==0,] <- 0
  values <- cbind(nref=tile$nref,ncg=tile$ncg,rates*tile$ncg,as.matrix(tile[,..variant]))
  stopifnot(all(is.finite(values)))
  prefix <- tile_prefix(values)
  colnames(prefix) <- colnames(values)
  parts <- list()
  for (band in bands) for (side in directions) {
    bounds <- tile_offsets(band,side)
    lo <- x$center%/%1000L+bounds[1L]
    hi <- x$center%/%1000L+bounds[2L]
    total <- prefix[hi+1L,]-prefix[lo+1L,]
    position <- x[,.(landmark,chrom,center,region=band,side=side,start=lo*1000L,end=hi*1000L)]
    parts[[paste(band,side)]] <- cbind(position,as.data.table(total))
  }
  sums <- rbindlist(parts)

  # 29s09.2  Count all underlying CpGs again in each half-open segment ----
  # Tile means were stored as float32. Direct site sums can therefore
  # differ in the last few digits. A missing common CpG is a missing
  # rate, even though its contribution to the total count is zero.
  sites <- read_sites(chr)
  stopifnot(identical(dimnames(sites$milli)[[2L]],samples$sample_id))
  counts <- site_bounds(sites$pos,sums$start,sums$end)
  common <- site_bounds(sites$pos[sites$common],sums$start,sums$end)
  stopifnot(all(counts$n==sums$nref),all(common$n==sums$ncg))
  check <- list()
  for (id in samples$sample_id) for (mark in c("mc","hmc")) {
    field <- paste(id,mark,sep="_")
    direct <- site_sum(float32(sites$milli[sites$common,id,mark]/1000),common)
    error <- abs(direct-sums[[field]])
    i <- which.max(error)
    if (any(error>1e-5+1e-6*abs(sums[[field]]))) stop(chr," ",sums$landmark[i]," ",field)
    check[[field]] <- data.table(chrom=chr,field=field,n=nrow(sums),max_error=error[i],
         landmark=sums$landmark[i],region=sums$region[i],side=sums$side[i])
  }

  # 29s09.3  Divide each paired DNA sum by the common CpG count ----
  n <- sums$ncg
  n[n==0] <- NA_real_
  width <- (sums$end-sums$start)/1000L
  sums[,(dna_fields):=lapply(.SD,function(v)v/n),.SDcols=dna_fields]
  sums[,(variant):=lapply(.SD,function(v)v/width),.SDcols=variant]
  sums[,c("start","end"):=NULL]
  cat(chr,nrow(sums),"sides,",sum(is.na(n)),"without common CpGs\n")
  list(data=sums,checks=rbindlist(check))
}
pieces <- parallel::mclapply(autos,measure_flanks,mc.cores=workers)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(autos[bad[1L]]," ",pieces[[bad[1L]]])
signals <- rbindlist(lapply(pieces,"[[","data"))
checks <- rbindlist(lapply(pieces,"[[","checks"))
signals <- signals[order(match(region,bands),match(side,directions),match(landmark,d$landmark))]
stopifnot(!anyDuplicated(signals,by=c("landmark","region","side")),nrow(signals)==6L*nrow(d))
print(signals[,.(sites=.N,empty=sum(ncg==0),median_ncg=median(ncg)),by=.(region,side)])
write_precise(signals,file.path(out,"side_dna_values.tsv.gz"))
write_precise(signals,file.path(out,"side_dna_values_8g.tsv.gz"),digits=8L)
write_precise(checks,file.path(out,"common_cg_checks.tsv"))
cat("Saved",nrow(signals),"side measurements, with the eight-digit handoff in",out,"\n")
