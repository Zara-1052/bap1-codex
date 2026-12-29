# 29_sides/non_cg_contrasts.R
# Pool the disjoint category counts before forming a fraction.
# Weight regions after conversion to percentages. A region with
# more covered cytosines does not receive additional genomic mass.
source("29_sides/non_cg_windows.R")
source("29_sides/shared_contrasts.R")
ch_categories <- list(CA=c("CAC","CAother"),CAC="CAC",CAother="CAother",CY=c("CC","CTC","CTother"),CTC="CTC")
ch_mice <- list(combined=c("ctrl","mut"))
for (chem in c("emseq","wgbs")) {
  ch_mice[[paste0(chem,"_all")]] <- pilot_mice
  ch_mice[[paste0(chem,"_common")]] <- pilot_mice
  ch_mice[[paste0(chem,"_independent")]] <- pilot_mice[c(1L,4L)]
}
ch_rates <- function(x,method,context) {
  ids <- ch_mice[[method]]
  values <- function(field) {
    pieces <- lapply(ch_categories[[context]],function(label) {
      columns <- paste(method,ids,label,field,sep="_")
      as.matrix(x[,..columns])
    })
    y <- Reduce("+",pieces)
    colnames(y) <- ids
    y
  }
  n <- values("n")
  total <- values("m")
  stopifnot(min(total)>=-1e-5,all(total<=n+1e-5))
  if (!endsWith(method,"_all")) stopifnot(all(n==n[,1L]))
  rate <- total*100/pmax(n,1L)
  rate[n==0L] <- NA_real_
  list(rate=rate,n=n)
}
read_ch_windows <- function(panel) {
  rows <- lapply(autos,function(ch)readRDS(file.path(ch_root,paste0(panel,"_",ch,".rds"))))
  x <- rbindlist(rows)
  stopifnot(!anyDuplicated(x$id),setequal(x$id,ch_windows()$id))
  x
}
ch_index <- function(x,d,band,label) {
  i <- match(paste(band,label,d$landmark,sep="_"),x$id)
  stopifnot(!anyNA(i),!anyDuplicated(i),identical(x$chrom[i],d$chrom))
  i
}
# The standard panels have two control and two mutant mice. Pooled
# tracks and the independent-mouse subset have one per condition.
condition_shift <- function(values) {
  n <- length(values)%/%2L
  mean(values[n+seq_len(n)])-mean(values[seq_len(n)])
}

