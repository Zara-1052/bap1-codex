# 91_alignment/section_91h2_real_summits.R
# Does DiffBind's summits switch change what it counts at the same coordinates?
# Unit  a fixed consensus region in each of two diagnostic libraries per run
# Inputs  four normalized count tables, six indexed BAMs and DiffBind 3.16
# Outputs  91_alignment/tables/summits/* for the two P12 modes and three Milo probes
# Working directory  research/R. Rscript 91_alignment/section_91h2_real_summits.R
# Use the diffbind environment with TMPDIR on writable storage.

suppressPackageStartupMessages({
    library(data.table)
    library(DiffBind)
    library(GenomicRanges)
    library(BiocParallel)
})
register(SerialParam())
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables/summits"
input <- "91_alignment/tables"
dpa <- "/data2/rs_256/workdir/DPA"
dev <- "/data/rs_256/workdir/aligned.aug10"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("DiffBind",as.character(packageVersion("DiffBind")),"\n")

# 91h2.1  Use the count file coordinates before changing the mode ------------
# The P12 pair gives a positive control for both switches. The three
# additional tests address near-even or ambiguous labels from 91h.
m <- fread(file.path(input,"model_columns.tsv"))[run=="p12ub_250823" & column %in% c("ctrl3","mut4")]
a <- fread(file.path(input,"alignments.tsv"))
p12 <- setNames(a$path[match(m$lib,a$lib)],m$column)
ub <- setNames(file.path(dev,"H2AK119ub_dev",paste0("sorted_H2AK119ub_ctrl_1_",c("early","late"),"_aligned_reads.bam")),
               paste0("H2AK119ub_ctrl_",c("early","late"),"_1"))
variant <- setNames(file.path(dev,paste0("H2AZ_mut_",c("early","late"),"_sorted_2"),"sorted",
                             paste0("sorted_H2AZub_mut_1_",c("early","late"),"_aligned_reads.bam")),
                    paste0("H2AZub_mut_",c("early","late"),"_1"))
paths <- list(p12_true=p12,p12_false=p12,ub_261011=ub,ub_261012=ub,zub_260401=variant)
prefix <- c(p12_true="250823_Bap1_early_K119ub",p12_false="250823_Bap1_early_K119ub",
       ub_261011="261011_Milo_H2AK119ub_ctrl_dev_diffbind",ub_261012="261012_Milo_K119ub_ctrl_dev_diffbind",
       zub_260401="260401_Milo_H2AzUb_mut_developmental_diffbind")
plan <- fread(file.path(input,"parity_files.tsv"))[include==TRUE]
stopifnot(all(file.exists(unlist(paths))),all(file.exists(paste0(unlist(paths),".bai"))))

# 91h2.2  Construct the two-sample object and count directly ----------------
# summit=TRUE routes to DiffBind's internal reads. FALSE preserves the
# overlap route. Count every fixed region, keeping duplicate flags at
# defaults. No test of condition is requested for these two-column probes.
recount <- function(id) {
    bams <- paths[[id]]
    choose <- basename(plan$path)==paste0(prefix[id],"_normalized_counts.csv")
    stopifnot(sum(choose)==1L)
    nc <- read.csv(plan$path[choose],check.names=FALSE)
    stopifnot(all(names(bams) %in% names(nc)))
    ranges <- GRanges(nc$seqnames,IRanges(nc$start,nc$end))
    bed <- file.path(out,paste0(id,"_sites.bed"))
    fwrite(data.table(chrom=nc$seqnames,start0=nc$start-1L,end=nc$end),bed,sep="\t",col.names=FALSE)
    first <- startsWith(id,"p12")
    sheet <- data.frame(SampleID=names(bams),Factor=if (first) "H2AK119ub" else "x",
                   Condition=if (first) c("ctrl","mut") else c("a","b"),
                   Replicate=if (first) c(3L,4L) else 1:2,
                   bamReads=unname(bams),Peaks=bed,PeakCaller="bed")
    db <- dba(sampleSheet=sheet)
    db$config$RunParallel <- FALSE
    option <- id!="p12_false"
    db <- dba.count(db,peaks=ranges,summits=option,filter=0,bParallel=FALSE)
    raw <- dba.peakset(db,bRetrieve=TRUE,score=DBA_SCORE_READS,DataType=DBA_DATA_FRAME)
    query <- paste(raw[[1]],raw[[2]],raw[[3]])
    keys <- paste(nc$seqnames,nc$start,nc$end)
    stopifnot(!anyDuplicated(keys),!anyDuplicated(query))
    index <- match(query,keys)
    raw$site <- index-1L
    write_precise(raw,file.path(out,paste0(id,"_counts.tsv.gz")))
    summaries <- lapply(names(bams),function(column) {
        x <- raw[[column]]
        y <- nc[[column]][index]
        use <- !is.na(y) & x>0
        if (!first) use <- use & y>0
        ratio <- y[use]/x[use]
        center <- median(ratio)
        data.table(test=id,column,summits=option,sites=length(x),matched=sum(!is.na(y)),positive=sum(use),
                 median=center,constant=mean(abs(ratio/center-1)<1e-6),
                 within=mean(abs(ratio/center-1)<.005),correlation=cor(x[use],y[use]),
                 sizes=paste(db$class[DBA_READS,],collapse="/"))
    })
    rbindlist(summaries)
}

# 91h2.3  Which switch reproduces the measured columns? --------------------
focus <- Sys.getenv("AUDIT_SUMMIT_PROBES","")
ids <- if (nzchar(focus)) strsplit(focus,",",fixed=TRUE)[[1]] else names(paths)
for (id in ids) {
    cat(format(Sys.time()),id,"\n")
    result <- recount(id)
    print(result)
    write_precise(result,file.path(out,paste0(id,"_summary.tsv")))
    invisible(gc(FALSE))
}
cat("Saved mode probes in",out,"\n")
