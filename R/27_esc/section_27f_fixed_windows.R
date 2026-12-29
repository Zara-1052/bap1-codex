# 27_esc/section_27f_fixed_windows.R
# Which parts of the mESC genome can be compared without defining a
# region from its knockout signal?
# Unit: a complete 5 kb autosomal mm10 window, later grouped up to 100 kb.
# Inputs: independent non-vector WT peaks, 03a genes and islands, 04a
# masks, unmasked FASTA, laboratory and ENCODE blacklists and gaps.
# Outputs: tables/regions/ peak inventory, masks and 5/25/50/100 kb panels.
# Working directory: research/R
# Rscript 27_esc/section_27f_fixed_windows.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/paired_alignments.R")
source("27_esc/window_features.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
archive <- file.path(work,"retained/polycomb/conway")
fa <- file.path(work,"reference_data/mm10.fa")
out <- "27_esc/tables/regions"
dir.create(file.path(out,"hidden"),recursive=TRUE,showWarnings=FALSE)
roster <- fread("27_esc/tables/sources/conway_libraries.tsv",integer64="double")
genes <- fread("03_regions/tables/all_genes.tsv.gz")
islands <- fread("03_regions/tables/islands.tsv.gz")
gaps <- read_bed(file.path(lab,"workdir/Func_annotation_v2/mm10_gaps.bed"))
black <- read_bed(file.path(lab,"workdir/milo/joint_state/h2az-joint-states-pipeline/resources/mm10-blacklist.v2.bed.gz"))
merged <- read_bed(file.path(repos,"mariner_hi-c/abc/reference/mm10_merged_blacklist.bed"))
sequence <- fread("04_reference/tables/sequence.tsv")
size <- 5000L
chunk_width <- 4000000L

# 27f.1  Inspect every submitted IP peak set, then identify WT calls ----
# The poorly supported H3K36me2 calls motivate a quantitative window
# analysis. The EV cultures under comparison supply no selection peaks.
ips <- roster[mark %in% c("tri","ac","ub","di")]
peaks <- reports <- files <- list()
for (i in seq_len(nrow(ips))) {
  ip <- ips[i]
  path <- file.path(archive,"peaks",paste0(ip$gsm,".bed.gz"))
  x <- fread(path,header=FALSE,col.names=c("chrom","start","end","name","score"))
  stopifnot(ncol(x)==5L,all(x$end>x$start & x$start>=0L),!anyNA(x$score))
  y <- x[chrom %in% mouse_autosomes]
  stopifnot(all(y$end<=sequence$length[match(y$chrom,sequence$chrom)]))
  peaks[[ip$gsm]] <- y
  files[[i]] <- ip[,.(gsm,title,url=sub("^ftp:","https:",file),file=path,
        bytes=file.size(path),sha256=sha_file(path),n=nrow(x))]
  reports[[i]] <- ip[,.(gsm,cell,mark,rep,title,n=nrow(x),auto=nrow(y),median_bp=median(y$end-y$start),
       median_score=median(y$score),min_score=min(y$score),max_score=max(y$score),id_example=x$name[1L])]
}
peak_table <- rbindlist(reports)
print(peak_table[cell %in% c("vec_wt","vec_ko"),.(gsm,title,n,auto,median_bp)])
control <- ips[cell=="wt"]
control_tags <- setNames(control$gsm,paste0("wt_",sub("^tri$","me3",control$mark)))
stopifnot(setequal(names(control_tags),c("wt_me3","wt_ac","wt_ub")))
print(control_tags)
saveRDS(peaks,file.path(out,"autosomal_peaks.rds"))
write_precise(rbindlist(files),file.path(out,"conway_peak_sources.tsv"))
write_precise(peak_table,file.path(out,"conway_peaks.tsv"))

# 27f.2  Count GC and CpGs with boundary-spanning dyads ----
# A CpG belongs to the bin containing C. Inspect one following base
# without assigning it to the GC numerator. Masked bases are literal Ns.
# Recover the additional hard-mask intervals from the 04a visibility bits.
chromosomes <- runs <- list()
Cbase <- charToRaw("C")
Gbase <- charToRaw("G")
Nbase <- charToRaw("N")
for (chr in mouse_autosomes) {
  visible <- readRDS(file.path("04_reference/masks",paste0(chr,".rds")))
  n <- visible$length
  interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n))
  bases <- charToRaw(as.character(Rsamtools::scanFa(fa,param=interval)[[1L]]))
  stopifnot(length(bases)==n,chunk_width%%size==0L,chunk_width%%8L==0L)
  features <- opening <- closing <- list()
  previous <- FALSE
  for (first in seq.int(0L,n-1L,by=chunk_width)) {
    last <- min(n,first+chunk_width)
    genomic <- bases[(first+1L):last]
    bytes <- visible$packed[(first%/%8L+1L):ceiling(last/8L)]
    bits <- matrix(rawToBits(bytes),nrow=8L)
    known <- as.logical(bits[8:1,,drop=FALSE])[seq_along(genomic)]
    extra <- !known & genomic!=Nbase
    boundary <- diff(c(previous,extra))
    previous <- tail(extra,1L)
    label <- as.character(first)
    opening[[label]] <- first+which(boundary==1L)-1L
    closing[[label]] <- first+which(boundary== -1L)-1L
    windows <- length(genomic)%/%size
    if (!windows) next
    at <- seq_len(size*windows)
    text <- genomic[at]
    following <- bases[first+at+1L]
    following[is.na(following)] <- Nbase
    if (first+length(at)==n) following[length(at)] <- Nbase
    by_window <- function(x) as.integer(colSums(matrix(x,nrow=size)))
    left <- first+size*(seq_len(windows)-1L)
    features[[label]] <- data.table(chrom=chr,start=left,end=left+size,
       gc=by_window(text==Cbase | text==Gbase),cg=by_window(text==Cbase & following==Gbase),
       missing=by_window(text==Nbase))
  }
  hidden <- data.table(start=unlist(opening,use.names=FALSE),
        end=c(unlist(closing,use.names=FALSE),if(previous) n))
  stopifnot(all(hidden$start<hidden$end),all(head(hidden$end,-1L)<tail(hidden$start,-1L)),
            sum(hidden$end-hidden$start)==sequence[chrom==chr,additional_N])
  saveRDS(hidden,file.path(out,"hidden",paste0(chr,".rds")))
  runs[[chr]] <- data.table(chrom=chr,bases=n,hard_hidden=sum(hidden$end-hidden$start),segments=nrow(hidden))
  windows <- rbindlist(features)
  for (i in c(nrow(windows)%/%10L,nrow(windows)%/%2L,nrow(windows)-1L)+1L) {
    text <- bases[(windows$start[i]+1L):windows$end[i]]
    sequence_text <- rawToChar(bases[(windows$start[i]+1L):min(windows$end[i]+1L,n)])
    stopifnot(windows$gc[i]==sum(text==Gbase)+sum(text==Cbase),
      windows$cg[i]==lengths(regmatches(sequence_text,gregexpr("CG",sequence_text,fixed=TRUE))))
  }
  chromosomes[[chr]] <- windows
  cat(format(Sys.time()),chr,nrow(windows),"complete windows,",nrow(hidden),"additional masked intervals\n")
  rm(bases,visible)
  gc(verbose=FALSE)
}
write_precise(rbindlist(runs),file.path(out,"mask_segments.tsv"))

# 27f.3  Preserve the mask, gene and independent peak indicators ----
# Mask a window for any overlap with ENCODE v2, a gap, or a missing
# reference base. The laboratory blacklist is a separate annotation.
grid <- rbindlist(chromosomes)
grid[,masked:=interval_counts(grid,black)>0L | interval_counts(grid,gaps)>0L | missing>0L]
grid[,lab_mask:=interval_counts(grid,merged)>0L]
grid[,genic:=interval_counts(grid,genes)>0L]
grid[,coding:=interval_counts(grid,genes[gene_type=="protein_coding"])>0L]
promoters <- genes[,.(chrom,start=tss-2500L,end=tss+2500L)]
grid[,promoter:=interval_counts(grid,promoters)>0L]
grid[,island:=interval_counts(grid,islands)>0L]
for (tag in names(control_tags)) grid[,(tag):=interval_counts(grid,peaks[[control_tags[[tag]]]])]
grid[,index:=.I-1L]
print(grid[masked==FALSE & wt_ac>0L & wt_me3==0L][1L])
saveRDS(grid,file.path(out,"grid.rds"))

# 27f.4  Combine 5 kb units strictly within a chromosome ----
# A qualifying active window overlaps WT H3K27ac without H3K27me3.
# Intergenic means no annotated gene and no WT H3K27me3 peak. The sets
# need not be mutually exclusive. Save masked rows for reassessment.
coverage <- list()
for (width in c(5L,25L,50L,100L)) {
  group <- coarse_grid(grid,width)
  for (tag in names(control_tags)) stopifnot(all(group[[tag]]==
      (interval_counts(group,peaks[[control_tags[[tag]]]])>0L)))
  group[,held:=chrom %in% paste0("chr",c(3,7,11,15,19))]
  group[,center:=start+width*500L]
  coverage[[as.character(width)]] <- group[,.(width_kb=width,windows=.N,valid=sum(!masked),
         active=sum(active & !masked),intergenic=sum(quiet & !masked),both=sum(active & quiet & !masked))]
  saveRDS(group,file.path(out,paste0(width,"kb.rds")))
}
summary <- rbindlist(coverage)
print(summary)
write_precise(summary,file.path(out,"eligible.tsv"))
cat("Saved fixed ESC windows and mask intervals in",out,"\n")
