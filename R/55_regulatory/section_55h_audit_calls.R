# 55_regulatory/section_55h_audit_calls.R
# Can we reconstruct every DNA percentage in the disjoint groups from integer calls?
# Unit: a positive-strand CG position inside one nominated 500 bp window.
# Inputs: 01b/c CpG positions and integers, 45ae histories, 53e words, 01a samples.
# Outputs: 55_regulatory/audit/{extraction.tsv,dyads.rds,windows.rds}.
# Working directory: research/R
# Rscript 55_regulatory/section_55h_audit_calls.R

source("53_sequence/word_grid.R")
source("55_regulatory/normal_profiles.R")
audit <- "55_regulatory/audit"
dir.create(audit,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
pools <- dna_pools()
grid <- regulatory_grid()
counts <- c("num_mC","num_hmC","num_modC","num_C")
data.table::setDTthreads(1L)

# 1. Derive the nominations from depths and signed chromatin changes.
# Keep a union across age screens so each recovered position has one
# integer record even if several assignments eventually use it.
kr <- with(grid,k4_pool>=10 & k4_d>.5 & ring_pool>=10 & ring_d>.5)
ac <- with(grid,ac_pool>=10 & ac_d< -.5)
stopifnot(all(kr==grid$flag_both),all(ac==grid$flag_ac_loss))
selected <- rep(FALSE,nrow(grid))
for (e in 1:2) for (a in 1:2) {
  first <- (grid[[paste0("total",e-1)]]+grid[[paste0("total",e+1)]])/2
  last <- (grid[[paste0("total",a+7)]]+grid[[paste0("total",a+9)]])/2
  gain <- last-first>=20
  stopifnot(all(gain==grid[[paste0("gain",e,a)]]))
  selected <- selected | gain
}
windows <- grid[selected & xor(kr,ac), ]
print(table(windows$flag_both))
print(head(windows[c("site","chrom","start","n","flag_both","flag_ac_loss")]))

# 2. Locate individual CpGs on the common grid. The window key is still
# zero based, while the row indices into the count arrays are one based.
recover_calls <- function(chr) {
  x <- windows[windows$chrom==chr, ]
  words <- read_words(chr)
  bin <- match(words$pos%/%500L*500L,x$start)
  keep <- which(!is.na(bin))
  index <- bin[keep]
  site <- x$site[index]
  pos <- words$pos[keep]
  code <- words$codes[keep]
  reference <- read_sites(chr)$pos
  i <- match(pos,reference)
  stopifnot(!anyNA(i),all(diff(reference)>=2),all(code>=0 & code<4096),
            all(tabulate(index,nrow(x))==x$n))
  calls <- array(0L,c(length(keep),16L,4L),dimnames=list(NULL,pools$sample_id,counts))
  for (age in c("P12","adult")) {
    raw <- read_counts(age,chr)
    columns <- which(pools$stage==age)
    stopifnot(identical(dimnames(raw)[[2]],pools$sample_id[columns]),
              identical(dimnames(raw)[[3]],c(counts,"num_total")))
    calls[,columns, ] <- raw[i, ,counts,drop=FALSE]
  }
  n <- calls[, ,"num_modC"]+calls[, ,"num_C"]
  stopifnot(min(n)>0,min(calls)>=0,all(calls[, ,1]+calls[, ,2]<=calls[, ,3]))
  total <- rowsum(n,index,reorder=FALSE)
  stopifnot(all(total==as.matrix(x[paste0("cov",0:15)])))
  # 3. Equal dyad weights matter. A ratio of summed counts would give
  # more weight to the better covered positions. The source window panel
  # stores the arithmetic mean as single precision.
  for (j in 1:3) {
    marker <- c("mc","hmc","total")[j]
    means <- rowsum(100*calls[, ,j]/n,index,reorder=FALSE)/x$n
    expected <- as.matrix(x[paste0(marker,0:15)])
    different <- which(float32(means)!=expected,arr.ind=TRUE)
    if (nrow(different)) {
      print(x[different[1,1],c("chrom","start","n","site")])
      stop(marker," mismatch in ",pools$sample_id[different[1,2]])
    }
  }
  cat(chr,nrow(x),"windows,",length(site),"sites\n")
  list(site=site,pos=pos,code=code,counts=calls,
       report=data.frame(chrom=chr,windows=nrow(x),dyads=length(site),max_depth=max(n),min_depth=min(n)))
}
parts <- parallel::mclapply(autosomes,recover_calls,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
report <- dplyr::bind_rows(lapply(parts,"[[","report"))
extract <- function(key) unlist(lapply(parts,"[[",key),use.names=FALSE)
raw <- array(0L,c(sum(report$dyads),16L,4L),dimnames=list(NULL,pools$sample_id,counts))
offset <- 0L
for (x in parts) {
  raw[offset+seq_along(x$site), , ] <- x$counts
  offset <- offset+length(x$site)
}
dyads <- list(site=extract("site"),pos=extract("pos"),code=extract("code"),counts=raw)
stopifnot(!is.unsorted(dyads$site),all(dyads$pos %/% 500L*500L==grid$start[dyads$site+1L]))
saveRDS(dyads,file.path(audit,"dyads.rds"))
saveRDS(windows,file.path(audit,"windows.rds"))
write_precise(report,file.path(audit,"extraction.tsv"))
cat("Saved",sum(report$dyads),"sites in",sum(report$windows),"windows in",audit,"\n")
