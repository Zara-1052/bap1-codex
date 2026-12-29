# 29_reference/section_29f02_chip_tiles.R
# Which public profiles can be integrated again from individual BigWig intervals?
# Unit    one area-weighted 1 kb autosomal tile within a single IP or input library
# Inputs  29f01 sample keys, retained public BigWigs, NPZ tile records and JSON receipts
# Outputs 29_reference/tables/tiles/ regenerated profiles, tile diagnostics, spot coordinates and source boundaries
# From research/R in mariner_env run
# Rscript 29_reference/section_29f02_chip_tiles.R

library(data.table)
setDTthreads(1L)
source("29_reference/chip_sources.R")
out <- public_root
dir.create(file.path(out,"tiles"),showWarnings=FALSE,recursive=TRUE)
study_dir <- file.path(study,"laas_bw")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
manifest <- rbindlist(list(matlik=fread(file.path(out,"matlik_manifest.tsv")),
                     laas=fread(file.path(out,"laas_manifest.tsv"))),idcol="study",fill=TRUE)
# The retained Laas files are always considered. A separate input
# folder may contain additional original GSM-numbered BigWigs.
manifest[,path:=file.path(raw_source,paste0(gsm,".bw"))]
manifest[!file.exists(path),path:=file.path(study_dir,paste0(gsm,".bw"))]
manifest[,original:=file.exists(path)]
print(manifest[,.N,by=.(study,original)])
print(manifest[original==TRUE,.(gsm,mark,age,role)])

# 29f02.1  Integrate consecutive intervals, including the terminal tile ----
# Windows are zero-based and half-open. Each partial interval contributes
# its number of bases times its height. A gap in this particular source
# would invalidate the cumulative area calculation.
narrow <- function(track,chrom,a,b) {
  intervals <- track$intervals(chrom,as.integer(a),as.integer(b))
  if (inherits(intervals,"python.builtin.NoneType")) stop("Absent intervals on ",chrom," at ",a)
  np <- reticulate::import("numpy",convert=FALSE)
  x <- array_from_file(np$asarray(intervals,dtype="float64"))
  start <- x[,1L]
  end <- x[,2L]
  height <- x[,3L]
  stopifnot(start[1L]<=a,end[length(end)]>=b,all(start[-1L]==end[-length(end)]))
  start[1L] <- a
  end[length(end)] <- b
  stopifnot(all(end>start),all(is.finite(height)),all(height>=0))
  edges <- seq(a,b-1,by=1000L)
  terminal <- pmin(edges+1000L,b)
  prefix <- c(0,array_from_file(np$cumsum((end-start)*height,dtype="float64")))
  interval <- findInterval(terminal,end,left.open=TRUE)+1L
  area <- prefix[interval]+(terminal-start[interval])*height[interval]
  signal <- diff(c(0,area))/(terminal-edges)
  if (min(signal)< -1e-7) stop("Negative area at ",chrom," ",edges[which.min(signal)])
  float32(pmax(0,signal))
}

# 29f02.2  Check each chromosome at seven randomly chosen full tiles ----
# Recreate the exact earlier generator stream separately for each
# accession. The original terminal tile is excluded from these draws.
# If a source is absent, leave its direct spot check missing.
one_track <- function(i) {
  row <- manifest[i]
  accession <- row$gsm
  archive <- file.path(chip_archive,paste0(accession,".npz"))
  metadata <- jsonlite::fromJSON(file.path(chip_archive,paste0(accession,".json")))
  stopifnot(metadata$gsm==accession,metadata$url==row$url,metadata$title==row$title,
            fingerprint(archive)==metadata$product_sha)
  np <- reticulate::import("numpy",convert=FALSE)
  generator <- np$random$default_rng(31275L)
  if (row$original) {
    stopifnot(file.size(row$path)==metadata$bytes,fingerprint(row$path)==metadata$source_sha)
    bw <- reticulate::import("pyBigWig",convert=FALSE)$open(row$path)
    on.exit(bw$close())
    # Coverage exceeds 2^31. Convert to double before crossing the
    # decoder boundary, avoiding signed 32-bit integer overflow.
    builtins <- reticulate::import_builtins(convert=FALSE)
    covered <- reticulate::py_to_r(builtins$float(bw$header()[["nBasesCovered"]]))
    stopifnot(covered>0)
    cat(accession,format(covered,scientific=FALSE),"covered bases\n")
    values <- list()
  } else values <- read_npz(archive,autos)
  probes <- list()
  for (chr in autos) {
    n <- bp[[chr]]
    if (row$original) {
      stopifnot(reticulate::py_to_r(bw$chroms(chr))==n)
      segments <- seq(0L,n-1L,by=5000000L)
      y <- unlist(lapply(segments,function(a) narrow(bw,chr,a,min(n,a+5000000L))),use.names=FALSE)
      values[[chr]] <- y
      saveRDS(y,file.path(out,"tiles",paste0(accession,"_",chr,".rds")))
    }
    y <- values[[chr]]
    stopifnot(length(y)==ceiling(n/1000L),all(y>=0),all(is.finite(y)))
    index <- array_from_file(generator$integers(0L,as.integer(length(y)-1L),size=7L))
    exact <- rep(NA_real_,length(index))
    if (row$original) {
      exact <- vapply(index,function(j) {
        a <- as.integer(j*1000L)
        reticulate::py_to_r(bw$stats(chr,a,a+1000L,exact=TRUE,type="mean"))[[1]]
      },0)
      stopifnot(all(abs(y[index+1L]-exact)<=1e-7+1e-6*abs(exact)))
    }
    probes[[chr]] <- data.table(gsm=accession,chrom=chr,tile=index,start=index*1000L,
                             end=index*1000L+1000L,stored=y[index+1L],direct=exact)
  }
  # Reproduce the original binary32 reduction and also retain the
  # double precision mean. The unverified source hashes are receipts.
  probes <- rbindlist(probes)
  y <- unlist(values[autos],use.names=FALSE)
  count <- length(y)
  average <- float32(as.numeric(reticulate::py_to_r(np$sum(np$array(y,dtype="float32"))))/count)
  check <- if (row$original) max(abs(probes$stored-probes$direct)) else NA_real_
  # A binary32 rank of 2,438,126.5 (zero-based) rather than the
  # double 2,438,126.46 controls the archived descriptive percentile.
  # Keep both. Downstream 5 kb ranks never use these pooled quantiles.
  index <- float32((count-1L)*float32(.99))
  j <- as.integer(floor(index))+1L
  ordered <- sort(y,partial=c(j,j+1L))
  q99 <- float32(ordered[j]+(index-floor(index))*(ordered[j+1L]-ordered[j]))
  result <- data.table(gsm=accession,title=row$title,age=row$age,role=row$role,reps=row$reps,url=row$url,
      bytes=metadata$bytes,source_sha=metadata$source_sha,product_sha=metadata$product_sha,tiles=count,
      fraction_zero=mean(y==0),mean=average,median=float32(median(y)),q99=q99,q99_double=quantile(y,.99),
      spot_checks=sum(is.finite(probes$direct)),max_error=check,original=row$original,full_mean=mean(y),
      study=row$study,mark=row$mark,antibody=row$antibody)
  cat(accession,count,"tiles,",result$spot_checks,"direct tests\n")
  list(record=result,probes=probes)
}
# Begin with the available sources. Missing sources do not prevent a
# downstream chromosome and reference comparison from the supplied tiles.
order <- order(!manifest$original,manifest$gsm)
parts <- parallel::mclapply(order,one_track,mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(manifest$gsm[order[bad[1]]]," ",parts[[bad[1]]])
summary <- rbindlist(lapply(parts,"[[","record"))
probes <- rbindlist(lapply(parts,"[[","probes"))
print(summary[,.(libraries=.N,tiles=sum(tiles),checks=sum(spot_checks)),by=.(study,original)])
write_precise(summary,file.path(out,"chip_tiles.tsv"))
write_precise(probes,file.path(out,"chip_probes.tsv.gz"))
cat("Saved public ChIP measurements and direct-test scope under",out,"\n")
