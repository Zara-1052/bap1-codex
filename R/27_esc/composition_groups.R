# 27_esc/composition_groups.R
# One indicator per group and class × overlay cell. A molecule can enter
# nested summaries, but each primary class is disjoint. In the matrix
# rows 1..32 correspond to four overlays per class, starting with 0.
membership_key <- function(classes) {
  code <- rep(0:7,each=4L)
  overlay <- rep(0:3,8L)
  binary <- vapply(0:7,function(k)code==k,logical(32L))
  colnames(binary) <- classes
  quiet <- code %in% c(0L,1L)
  deep <- overlay>=2L
  pc <- overlay%%2L==1L
  cbind(binary,quiet=quiet,outside_peaks=code<=2L,
        flank_pc=code==2L & pc,flank_act=code==2L & !pc,
        quiet_deep=quiet & deep,quiet_near=quiet & !deep,readable=code<7L)
}

# Collapse the same archive stratum or chromosome in both WT and KO.
# One complete count matrix yields all leave-one-out denominators.
omitted_counts <- function(cube,lookup) {
  chrom <- apply(cube,c(1L,3L),sum)%*%lookup
  block <- apply(cube,c(2L,3L),sum)%*%lookup
  totals <- colSums(chrom)
  stopifnot(all(totals==colSums(block)))
  list(all=totals,chromosome=sweep(-chrom,2L,totals,"+"),
       stratum=sweep(-block,2L,totals,"+"),by_block=block)
}
sampling_se <- function(leave_one) {
  n <- length(leave_one)
  sqrt((n-1)/n*sum((leave_one-mean(leave_one))^2))
}

# Compare each submission pair directly and, in the sensitivity, all
# crossed pairs. Rows must have the same mode, mask and primary group.
library_pairs <- function(libraries,by_number=TRUE) {
  data <- libraries[group!="unreadable"]
  key <- c("mark","mode","mask","group")
  fields <- c("gsm","rep","n","share","cal_rx","cal_fly","enrich","cal_rx_per_mb")
  columns <- c(key,fields)
  control <- data[cell=="vec_wt",..columns]
  knockout <- data[cell=="vec_ko",..columns]
  if (by_number) key <- c(key,"rep")
  merge(control,knockout,by=key,suffixes=c("_wt","_ko"),allow.cartesian=TRUE)
}
