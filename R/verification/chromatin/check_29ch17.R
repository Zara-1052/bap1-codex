source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
source("shared/measurements.R")
# The 50 bp grid and 200 bp segment edges coincide. Check all 30
# tracks by summing their prefixes at every genomic boundary. This
# bypasses the segment and multiple-window weights used in 29ch11.
x <- new("tracks/chromosome_sums.tsv")
s <- new("state_segments.tsv.gz")[autosomal==TRUE]
tracks <- record("24_scale/tables","track_totals.tsv",chars=c("old_date","new_date"))[mark %in% c("H2AK119ub","H3K27ac","H3K27me3")]
predicted <- readRDS(file.path(out,"tracks/predicted_profiles.rds"))
expected <- checks <- list()
for (k in 1:19) {
  chr <- paste0("chr",k)
  lab <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
  index <- which(s$chrom==chr)
  d <- s[index]
  stopifnot(all(d$start==predicted$keys$start[index]),all(d$row==predicted$keys$row[index]))
  for (i in seq_len(nrow(tracks))) {
    values <- read_track(chr,tracks$name[i])
    total_missing <- sum(is.na(values))
    values[is.na(values)] <- 0
    # Compare the two unmasked predictions on chromosome-specific
    # bins to direct range sums of the printed 6-decimal heights.
    signal <- unique(values)
    rounded <- as.numeric(sprintf("%.6f",signal))[match(values,signal)]
    first <- d$mid%/%50L
    for (region in c("window","centre")) {
      half <- if (region=="window") 100L else 10L
      padded <- c(numeric(half),rounded,numeric(half))
      left <- first+1L
      right <- first+2L*half
      # Reduce over 50 bp positions with a running sum in units of
      # one millionth, recovering the mean of the 10 bp grid.
      bins <- c(0,cumsum(as.double(round(1e6*padded))))
      average <- (bins[right+1L]-bins[left])/(2*half*1e6)
      label <- sub("[.]bw$","",tracks$track[i])
      err <- abs(average-predicted[[region]][index,label])
      checks[[paste(chr,i,region)]] <- data.table(chrom=chr,track=label,region=region,
                    n=length(index),max_abs=max(err),fail=sum(err>1e-10))
    }
    values[lab>=7L] <- 0
    prefix <- c(0,cumsum(values))
    sums <- function(begin,end) {
      first <- pmax(0L,begin%/%50L)
      after <- pmin(length(values),end%/%50L)
      prefix[after+1L]-prefix[first+1L]
    }
    totals <- d[,.(seg_sum=sum(sums(start,end)),win_sum=sum(sums(mid-5000L,mid+5000L))),by=id]
    totals[,c("chrom","track","total","missing"):=list(chr,tracks$track[i],sum(values),total_missing)]
    expected[[paste(chr,i)]] <- totals
  }
  cat(format(Sys.time()),chr,"30 tracks checked\n")
}
coverage <- rbindlist(checks)
write_precise(coverage,"verification/chromatin/fields/29ch17_profiles.tsv")
stopifnot(sum(coverage$fail)==0L)
cat("Window and center profiles:",sum(coverage$n),"values, maximum",max(coverage$max_abs),"\n")
# Rounding of prefixes from 2-4 million single-precision bins
# limits absolute precision in nearly empty intervals. Require
# 1e-7 plus 1e-12 relative on the summed track intensities.
compare_tables("29ch11_bases",x,rbindlist(expected),c("chrom","track","id"),
      c("seg_sum","win_sum","total"),1e-7,1e-12,thresholds=list(seg_sum=0,win_sum=0))

# Verify the largest residual and all match flags. The means of the
# chosen worst-case intervals are also recomputed from unbinned
# original BigWig bases in full precision.
res <- new("tracks/current_matches.tsv")
stopifnot(nrow(res)==348L)
pybw <- reticulate::import("pyBigWig",convert=FALSE)
sources <- record("02_chromatin_signals/tables","chromatin_tracks.tsv")
current <- list()
for (sample_name in unique(res$label)) {
  file <- sources[basename(path)==paste0(sample_name,".bw"),path][1L]
  bw <- pybw$open(file)
  test <- res[res$label==sample_name]
  for (i in 1:nrow(test)) {
    spec <- test[i]
    row <- s[id==spec$id & s$row==spec$bed_row]
    stopifnot(nrow(row)==1L)
    radius <- if (test$region[i]=="window") 5000L else 500L
    bases <- array_from_file(bw$values(row$chrom,as.integer(row$mid-radius),as.integer(row$mid+radius),numpy=TRUE))
    bases[is.na(bases)] <- 0
    repeated <- mean(as.numeric(sprintf("%.6f",colMeans(matrix(bases,nrow=10L)))))
    current[[paste(spec$matrix,spec$region,sample_name)]] <- data.table(matrix=spec$matrix,
            label=sample_name,region=spec$region,bed_row=spec$bed_row,current=repeated)
  }
  bw$close()
}
compare_tables("29ch17_exemplars",res[,.(matrix,label,region,bed_row,current)],rbindlist(current),
               c("matrix","label","region","bed_row"),"current",1e-10)
earlier <- startsWith(res$matrix,"matrix_addison_h2ak119ub_")
print(res[,.(matrices=uniqueN(matrix),n=sum(n),differences=sum(different),
             worst=max(max_abs)),by=.(early=startsWith(matrix,"matrix_addison_h2ak119ub_"),region)])
stopifnot(all(res$different[!earlier]==0L),all(res$different[earlier]>0L),
           sum(res$different[earlier & res$id=="S3" & res$region=="window"])==92966L)
cat("All currently reproducible profiles agree within 1e-10. Earlier H2AK119ub versions kept separate.\n")

