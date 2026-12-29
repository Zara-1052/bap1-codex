# 29_k36/section_29k09_same_interval.R
# Do the two K36 measurements agree when evaluated in exactly the same peak interval?
# Unit    a previously nominated H3K36me2 or H3K36me3 peak with all six marks measured
# Inputs  29k08 exact assignments, 01b common CpGs, 02b histone grids and 29c04 masks
# Outputs 29_k36/tables/legacy/assigned.rds with both locus definitions and same-interval measurements
# From research/R in mariner_env run
# Rscript 29_k36/section_29k09_same_interval.R

library(data.table)
setDTthreads(1L)
source("29_k36/colocated_signals.R")
source("shared/decimal_input.R")
out <- "29_k36/tables/legacy"
genes <- as.data.table(tsv_decimal(file.path(out,"old_profile.tsv.gz")))
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
masks <- readRDS("29_coding/tables/masks.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29k09.1  Select original nominated coordinates without replacing them ----
# The same gene may contribute one interval of each kind. Keep masked
# coordinates in the measurement file. Exclusions occur in 29k10.
as_loci <- function(label) {
  selected <- genes[is.finite(genes[[paste0(label,"_Fold")]])]
  field <- function(name) selected[[paste(label,name,sep="_")]]
  x <- data.table(chrom=field("seqnames"),start=as.integer(field("start"))-1L,end=as.integer(field("end")),
          old_gene=selected$gene,anchor=label,reported=field("fold"),fdr=field("fdr"))
  x <- x[chrom %in% autos]
  cbind(x,overlap_flags(x,masks))
}
sites <- rbind(as_loci("me2"),as_loci("me3"))
stopifnot(!anyDuplicated(sites,by=c("anchor","old_gene")))
print(sites[,.(n=.N,clean=sum(clean)),by=anchor])

# 29k09.2  Measure each signal and use the common CpG positions ----
# Histone means retain binary64 for ranking. DNA first averages
# position-level fractions as in 03b, which stores binary32 means.
measure_loci <- function(chr) {
  indices <- which(sites$chrom==chr)
  x <- sites[indices]
  signal <- vapply(site_fields,function(id) {
    y <- read_track(chr,id,bins)
    signal_mean(y,x$start,x$end)
  },numeric(nrow(x)))
  dna <- as.data.table(common_cpg_means(read_sites(chr),x$start,x$end))
  cat(chr,nrow(x),"nominated peaks,",sum(dna$ncg==0L),"without a common CpG\n")
  cbind(data.table(index=indices),as.data.table(signal),dna)
}
pieces <- parallel::mclapply(autos,measure_loci,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.data.frame,TRUE))
if (length(bad)) stop(autos[bad[1]]," ",pieces[[bad[1]]])
measurements <- rbindlist(pieces)[order(index)]
stopifnot(identical(measurements$index,seq_len(nrow(sites))))
print(head(measurements[,c("index","ncg",site_fields[1:3]),with=FALSE]))
saveRDS(measurements,file.path(out,"assigned_measurements.rds"))

# 29k09.3  Keep both K36me2 definitions and alternative contrasts ----
combined <- cbind(sites,same_interval(measurements),dna_means(measurements),measurements[,.(ncg)])
print(head(combined[,.(old_gene,anchor,reported,k36me2_d,k36me2_all_d,k36me3_d)]))
saveRDS(combined,file.path(out,"assigned.rds"))
cat("Saved common-interval measurements for",nrow(combined),"nominations in",out,"\n")
