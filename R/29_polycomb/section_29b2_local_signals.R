# 29_polycomb/section_29b2_local_signals.R
# Do H3K27me3 responses depend on the choice of local window?
# Unit    a fixed landmark, with one signal per replicate and common CpG fractions by pool
# Inputs  29b1 keys, 03b measurements, 01 and 02 sample manifests, mm10 sequence
# Outputs 29_polycomb/tables/landmarks/ four-window peak and two-window gene measurements
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b2_local_signals.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/landmark_signals.R")
out <- "29_polycomb/tables/landmarks"
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
assays <- names(panels)
focus <- Sys.getenv("BAP1_POLYCOMB_ASSAYS")
if (nzchar(focus)) assays <- intersect(assays,strsplit(focus,",",fixed=TRUE)[[1]])
stopifnot(length(assays)>0L)
print(histone_key[track %in% histone_fields,.N,by=.(stage,mark,condition)])
print(dna_key[,.(pools=.N),by=.(stage,condition)])

# 29b2.1  Inspect one H2AK119ub site across control and mutant libraries ----
# Signal is averaged over bases in 03b. Now take log2(1 + signal) for
# each track. The two me3 halves help distinguish general acquisition
# from a response concentrated in one set of tracks.
example <- as.data.table(read_panel("ub","local"))[1L]
ctrl <- track_key("adult","me3","ctrl")
mut <- track_key("adult","me3","mut")
print(example[,c("chrom","start","end","nref","ncg",ctrl,mut),with=FALSE])
print(histone_summary(example,"me3",ctrl,mut))
print(dna_means(example)[,.(mc_c,hmc_c,share_c,mc_m,hmc_m,share_m,share_d)])

# 29b2.2  Use the reference C position as the CpG membership key ----
# Include one extra base on the right only for detecting CG pairs.
# Genomic GC and N fractions use the original window length.
sequence_context <- function(a) {
  regions <- GenomicRanges::GRanges(a$chrom,IRanges::IRanges(a$start+1L,a$end+1L))
  sequence <- Rsamtools::scanFa(genome,param=regions)
  counts <- Biostrings::vcountPattern("CG",sequence,fixed=TRUE)
  if (!all(counts==a$nref)) stop("Unexpected CpG count at row ",a$row[which(counts!=a$nref)[1L]])
  core <- Biostrings::subseq(sequence,end=IRanges::width(sequence)-1L)
  bases <- Biostrings::letterFrequency(core,c("GC","N"))
  width <- a$end-a$start
  data.table(gc=float32(bases[,1L]/width),cpg=counts,nfrac=float32(bases[,2L]/width))
}

# 29b2.3  Align by the immutable assay row, including ineligible sites ----
# A full peak can lack a summit. It still has a body entry in 03b
# but is absent from all four centered-panel comparisons.
measure_windows <- function(assay) {
  landmarks <- readRDS(file.path(out,paste0(assay,"_anchor.rds")))
  summary <- list()
  for (window in panels[[assay]]) {
    source <- as.data.table(read_panel(assay,window))
    rows <- match(landmarks$row,source$row)
    if (anyNA(rows)) stop("No measurement for ",landmarks$landmark[which(is.na(rows))[1L]])
    stopifnot(!anyDuplicated(source$row))
    x <- source[rows]
    stopifnot(identical(x$chrom,landmarks$chrom),identical(x$row,landmarks$row))
    histones <- mark_means(x)
    dna <- dna_means(x)
    values <- cbind(x[,.(row,start,end,nref,ncg)],histones,dna)
    if (window %in% c("near","tss")) values <- cbind(values,sequence_context(x))
    stopifnot(!anyDuplicated(names(values)),all(is.na(values$mc_c)==(values$ncg==0)))
    saveRDS(values,file.path(out,paste0(assay,"_",window,".rds")))
    summary[[window]] <- data.table(assay,window,n=nrow(values),excluded=nrow(source)-length(rows),
       no_common=sum(values$ncg==0),no_reference=sum(values$nref==0),available=sum(landmarks$eligible))
    cat(assay,window,nrow(values),"sites and",ncol(values),"fields\n")
  }
  rbindlist(summary)
}
pieces <- parallel::mclapply(assays,measure_windows,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.data.frame,TRUE))
if (length(bad)) stop(assays[bad[1]]," ",pieces[[bad[1]]])
summary <- rbindlist(pieces)
print(summary)
if (length(assays)==4L) fwrite(summary,file.path(out,"window_summary.tsv"),sep="\t")
cat("Saved local and gene panels under",out,"\n")
