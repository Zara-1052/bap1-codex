# 81_joint_sites/site_geometry.R
# A row may contain two disjoint arms. Evaluate their endpoints in
# ascending genomic order before combining their numerators.
source("80_discordance/intervals.R")
source("shared/measurements.R")
source("shared/precision.R")
source("69_strand_index/converted_words.R")
joint_root <- "81_joint_sites"
joint_tables <- file.path(joint_root,"tables")
contexts <- c("CAC","CC","CTC","other_CA")
joint_boundaries <- function(regions) {
  zones <- names(discord_zones)
  arms <- do.call(rbind,lapply(zones,function(name) discord_arms(regions,name)))
  stopifnot(all(arms[,1]<=arms[,2]),all(arms[,2]<=arms[,3]),all(arms[,3]<=arms[,4]))
  list(arms=arms,row=rep(regions$row,length(zones)),zone=rep(zones,each=nrow(regions)))
}
dyad_index <- function(pos,arms) {
  offsets <- matrix(findInterval(as.vector(arms),pos,left.open=TRUE),ncol=4L)
  n <- (offsets[,2]-offsets[,1])+(offsets[,4]-offsets[,3])
  list(edges=offsets,n=n)
}
arm_sum <- function(cumulative,idx) {
  stopifnot(cumulative[1]==0)
  (cumulative[idx[,2]+1L]-cumulative[idx[,1]+1L])+
    (cumulative[idx[,4]+1L]-cumulative[idx[,3]+1L])
}
# Use double precision in genomic order. Preserve the final
# single-precision store. Mean over sites, never over two arm means.
measure_arms <- function(values,offsets,n=NULL) {
  total <- c(0,as.numeric(stats::filter(values,1,method="recursive")))
  result <- arm_sum(total,offsets)
  if (!is.null(n)) result <- result/ifelse(n>0,n,NA_real_)
  float32(result)
}

# The reference coordinate is the C on the plus strand or the G
# representing a minus-strand C. Use two padded flanking bases even
# at a processing boundary. The CC branch also requires a known third
# base. Preserve the original test on that base for non-CAC CA.
ch_classes <- function(padded,pos) {
  i <- pos+3L
  center <- padded[i]
  up <- padded[i-1L]
  up2 <- padded[i-2L]
  down <- padded[i+1L]
  down2 <- padded[i+2L]
  A <- charToRaw("A")
  C <- charToRaw("C")
  G <- charToRaw("G")
  T <- charToRaw("T")
  N <- charToRaw("N")
  plus <- center==C & down2!=N
  minus <- center==G & up2!=N
  list(CAC=(plus & down==A & down2==C) | (minus & up==T & up2==G),
       CC=(plus & down==C) | (minus & up==G),
       CTC=(plus & down==T & down2==C) | (minus & up==A & up2==G),
       other_CA=(plus & down==A & down2!=C) | (minus & up==T & up2!=G))
}
# The later comparison with four named pilot mice needs just CAC
# and CC. HDF5 stores the observed values at their source precision.
save_deep_sites <- function(handle,key,data) {
  np <- reticulate::import("numpy",convert=FALSE)
  group <- handle$create_group(key)
  for (field in c("p","ctrl","mut")) {
    field_type <- if (field=="p") "int32" else "float32"
    group$create_dataset(field,data=np$array(data[[field]],dtype=field_type),
              chunks=reticulate::tuple(262144L),compression="gzip",compression_opts=1L,shuffle=TRUE)
  }
}
