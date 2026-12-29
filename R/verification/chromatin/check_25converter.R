# Rscript verification/chromatin/check_25converter.R
# Independent query-name pairing from indexed BAM chunks. Require exact
# endpoints, MAPQ, duplicate multiplicity, TLEN direction and counts.
# Fractions in check1 were displayed to six decimal places.
source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
samtools <- file.path(work,"environments/mariner_env/bin/samtools")
root <- file.path(work,"retained/opus")
out <- "verification/chromatin"
ref <- "../reviews/opus_audit/fix_rerun/verify/results"
registry <- fread("25_assays/tables/library_key.tsv")
samples <- registry[library %in% c("H2AK119ubEarlyMut4","Ring1Bctrl4")]
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) samples <- samples[library==focus]
stopifnot(nrow(samples)>0)
same_rows <- function(x,y) {
  setorderv(x,names(x))
  setorderv(y,names(y))
  nrow(x)==nrow(y) && all(vapply(names(x),function(k) all(x[[k]]==y[[k]]),TRUE))
}
for (i in seq_len(nrow(samples))) {
  lib <- samples[i]
  path <- paste0(lib$name,".parquet")
  full <- as.data.table(read_parquet(file.path(root,"fragments",path)))
  old <- as.data.table(read_parquet(file.path(root,"fragments_halfpair_superseded",path)))
  sizes <- Rsamtools::scanBamHeader(lib$bam)[[1L]]$targets
  keep <- Rsamtools::scanBamFlag(isSecondaryAlignment=FALSE,isSupplementaryAlignment=FALSE,
                                  isProperPair=TRUE)
  data <- list()
  for (j in 1:19) {
    chr <- paste0("chr",j)
    interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,sizes[chr]))
    columns <- c("pos","mpos","flag","isize","mapq","qname","rname","mrnm","cigar")
    args <- Rsamtools::ScanBamParam(which=interval,flag=keep,what=columns)
    d <- as.data.table(Rsamtools::scanBam(lib$bam,param=args)[[1L]])
    d[,left:=pmin(pos,mpos)-1L]
    d[,span:=abs(isize)]
    d[,end:=pos-1L+GenomicAlignments::cigarWidthAlongReferenceSpace(cigar)]
    r1 <- d[bitwAnd(flag,64L)!=0L]
    r2 <- d[bitwAnd(flag,128L)!=0L]
    use <- function(x) x[as.character(rname)==as.character(mrnm) & span>0L & span<65535L]
    a <- use(r1)
    b <- use(r2)
    y <- b[match(a$qname,qname)]
    stopifnot(!anyNA(y$qname),!anyDuplicated(b$qname),all(y$qname==a$qname))
    left <- pmin(a$pos,y$pos)-1L
    span <- pmax(a$end,y$end)-left
    z <- full[ch==j]
    previous <- old[ch==j]
    manual <- system2(samtools,c("view","-c","-f",66L,"-F",2304L,shQuote(lib$bam),chr),stdout=TRUE)
    stopifnot(is.null(attr(manual,"status")))
    data[[chr]] <- data.table(chrom=chr,samtools_r1=as.numeric(manual),r1=nrow(r1),r2=nrow(r2),
        r1_unique_qname=uniqueN(r1$qname),r1_diffchr=sum(as.character(r1$rname)!=as.character(r1$mrnm)),
        r1_tlen0=sum(r1$isize==0L),r1_span_ge_65535=sum(r1$span>=65535L),
        expected=nrow(a),parquet=nrow(z),multiset_r1=same_rows(a[,.(left,span,mapq)],z[,.(left,span,mapq)]),
        multiset_r2=same_rows(b[,.(left,span)],z[,.(left,span)]),pairs_both_mates=nrow(y),
        coord_agree=mean(left==a$left & span==a$span),q30_r1=sum(a$mapq>=30L),
        q30_pairmin=sum(pmin(a$mapq,y$mapq)>=30L),old_rows=nrow(previous),
        old_is_tlenpos_subset=same_rows(previous[,.(left,span,mapq)],z[tlen_pos==1L,.(left,span,mapq)]),
        tlen_pos_frac=mean(z$tlen_pos))
    cat(format(Sys.time()),lib$name,chr,nrow(a),"templates\n")
    rm(d,r1,r2,a,b,y,z)
    gc()
  }
  name <- paste0("check1_",lib$name,".tsv")
  x <- rbindlist(data)
  fwrite(x,file.path(out,paste0("25_",name)),sep="\t")
  compare_printed(paste0("25_bam_",lib$library),x,file.path(ref,name),"chrom","%.6f",c("tlen_pos_frac","coord_agree"))
}
