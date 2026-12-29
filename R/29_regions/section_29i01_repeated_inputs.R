# 29_regions/section_29i01_repeated_inputs.R
# Are the control tracks in the two public chromatin series statistically independent?
# Unit    one clean pair of adjacent 1 kb tiles and each pair of control libraries
# Inputs  29f01–02 public measurements, 29c04 masks and 04 autosomal lengths
# Outputs 29_regions/tables/ input correlations, paired-tile eligibility, caps and exact agreement counts
# From research/R in mariner_env run
# Rscript 29_regions/section_29i01_repeated_inputs.R

library(data.table)
setDTthreads(1L)
source("29_regions/tile_sources.R")
out <- regional_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
inputs <- deposits[role=="input"]
masks <- readRDS("29_coding/tables/masks.rds")
stopifnot(nrow(inputs)==19L)
print(inputs[,.(gsm,age,mark)])

# 29i01.1  Keep two complete adjacent kilobases per comparison ----
# Adjacent differences suppress slow coverage changes. A matching
# local pattern is more informative than a shared chromosome trend.
# The last partial interval and any masked pair leave both analyses.
raw_parts <- difference_parts <- decisions <- list()
for (chr in autos) {
  values <- public_values(chr,inputs$gsm)
  n <- nrow(values)%/%2L
  start <- (seq_len(n)-1L)*2000L
  windows <- data.table(chrom=chr,start,end=start+2000L)
  keep <- clear_of_masks(windows,masks) & windows$end<=bp[[chr]]
  rows <- rep(keep,each=2L)
  x <- values[which(rows),,drop=FALSE]
  right <- seq.int(2L,nrow(x),2L)
  raw_parts[[chr]] <- x
  difference_parts[[chr]] <- float32(x[right-1L,]-x[right,])
  decisions[[chr]] <- cbind(windows,keep)
  cat(chr,sum(keep),"usable pairs of",n,"\n")
}
raw <- do.call(rbind,raw_parts)
differences <- do.call(rbind,difference_parts)
fwrite(rbindlist(decisions),file.path(out,"input_tile_pairs.tsv.gz"),sep="\t")

# 29i01.2  Limit extreme repetitive coverage only for correlation ----
# The original scalar percentile and resulting caps used float32.
# Keep that arithmetic separate from unmodified exact equality.
cap_track <- function(x,signed=FALSE) {
  position <- float32((nrow(x)-1L)*float32(.995))
  lo <- floor(position)+1L
  p <- position-floor(position)
  cutoffs <- apply(abs(x),2L,function(v) {
    a <- sort(v,partial=c(lo,lo+1L))[c(lo,lo+1L)]
    step <- float32(a[2L]-a[1L])
    if (p>=.5) float32(a[2L]-float32((1-p)*step)) else float32(a[1L]+float32(p*step))
  })
  z <- x
  for (i in seq_along(cutoffs)) {
    lower <- if (signed) -cutoffs[i] else 0
    z[,i] <- pmax(lower,pmin(cutoffs[i],x[,i]))
  }
  centered <- sweep(z,2L,colMeans(z),"-")
  product <- crossprod(centered)
  list(rho=cov2cor(product),limits=cutoffs)
}
levels <- cap_track(raw)
local <- cap_track(differences,TRUE)
write_precise(data.table(gsm=inputs$gsm,raw=levels$limits,difference=local$limits),file.path(out,"input_caps.tsv"))

# 29i01.3  Count ties and positive ties before drawing a conclusion ----
# A common absence of reads alone is not evidence of a shared
# file. Keep positive agreement distinct from coincident zeros.
pairs <- combn(seq_len(nrow(inputs)),2L,simplify=FALSE)
comparisons <- rbindlist(lapply(pairs,function(k) {
  i <- k[1L]
  j <- k[2L]
  equal <- raw[,i]==raw[,j]
  data.table(first=inputs$gsm[i],second=inputs$gsm[j],stage1=inputs$age[i],stage2=inputs$age[j],
        mark1=inputs$mark[i],mark2=inputs$mark[j],n=nrow(raw),rho_raw=levels$rho[i,j],
        rho_diff=local$rho[i,j],n_exact=sum(equal),n_positive_equal=sum(equal & raw[,i]>0))
}))[order(-rho_diff)]
print(head(comparisons))
write_precise(comparisons,file.path(out,"regional_input_agreement.tsv"))
cat("Saved",nrow(comparisons),"inter-input comparisons in",out,"\n")
