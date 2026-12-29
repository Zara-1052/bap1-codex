# 92_provenance/section_92r1_read_lengths.R
# Are the first records of a coordinate-sorted BAM representative of the full library?
# Unit  a read-1 alignment in a lab RING1B, early H2AK119ub or MeCP2-GST library
# Inputs  91a BAM registry and original laboratory files
# Outputs  92_provenance/tables/read_scope/ with both samples, exact primary alignment
#          depths and fractions by chromosome class, length and template sign
# Working directory  research/R. Rscript 92_provenance/section_92r1_read_lengths.R

suppressPackageStartupMessages({library(data.table);library(Rsamtools)})
source("shared/precision.R")
setDTthreads(1L)
out <- "92_provenance/tables/read_scope"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
ring <- fread(file.path(sheets,"Ring1B_instance_3rep.csv"))
p12 <- fread(file.path(sheets,"P12_K119ubsamples_instance.csv"))
gst <- fread(file.path(sheets,"MeCP2_adult_Fall2025.csv"))
registry <- fread("91_alignment/tables/alignments.tsv")
paths <- c(ring$bamReads[1],p12$bamReads[1],gst$bamReads[1])
id <- match(paths,registry$path)
stopifnot(!anyNA(id),!anyDuplicated(id))
samples <- registry[id,.(lib,path,file=basename(path))]
print(samples)
write_precise(samples,file.path(out,"libraries.tsv"))
system2(sam,"--version")

# 92r1.1  Recreate the earlier coordinate prefix and the name-based draw --
# samtools samples each template consistently by name. Keep all flags in
# that draw before taking read 1 in R. A read with no sequence occupies
# the single-character '*' field of the historical text representation.
fields <- c("qname","flag","rname","pos","qwidth","isize","mapq")
read_one <- ScanBamParam(what=fields,flag=scanBamFlag(isFirstMateRead=TRUE))
fraction <- .002
seed <- 7L
selection <- sprintf("%d.%03d",seed,round(fraction*1000))
n_prefix <- 200000L
read_first <- function(path,n) {
    file <- BamFile(path,yieldSize=400000L,index=character())
    open(file)
    on.exit(close(file))
    data <- list()
    repeat {
        block <- scanBam(file,param=read_one)[[1L]]
        if (!length(block$flag)) break
        data[[length(data)+1L]] <- as.data.table(block)
        if (sum(vapply(data,nrow,integer(1)))>=n) break
    }
    x <- head(rbindlist(data),n)
    x[is.na(qwidth),qwidth:=1L]
    x
}
describe <- function(x) {
    sizes <- x[,.(n=.N),by=qwidth]
    sizes[,fraction:=n/sum(n)]
    summary <- x[,.(n=.N,low=mean(mapq<10L),positive=sum(isize>0L),long=sum(isize>500L),
                 short=sum(isize>0L & isize<120L),full=mean(qwidth %in% c(100,101,150,151)))]
    list(summary=summary,lengths=sizes)
}
draws <- list()
for (i in seq_len(nrow(samples))) {
    info <- samples[i]
    cat(format(Sys.time()),"read-prefix and template draw",info$lib,"\n")
    prefix <- read_first(info$path,n_prefix)
    stopifnot(nrow(prefix)==n_prefix)
    tmp <- file.path(tempdir(),"random.bam")
    args <- c("view","-b","-s",selection,"-o",tmp,info$path)
    cat(sam,paste(args,collapse=" "),"\n")
    stopifnot(system2(sam,shQuote(args))==0)
    random <- read_first(tmp,Inf)
    saveRDS(list(prefix=prefix,random=random),file.path(out,paste0(info$lib,"_samples.rds")))
    draws[[info$file]] <- list(prefix=describe(prefix),random=describe(random))
}
combine <- function(which) rbindlist(lapply(draws,function(d)
        rbindlist(lapply(d,"[[",which),idcol="sample")),idcol="file")
print(combine("summary"))
write_precise(combine("summary"),file.path(out,"subsamples.tsv"))
write_precise(combine("lengths"),file.path(out,"lengths.tsv"))

# 92r1.2  Count all mapped primary records on chromosome 19 ---------------
# The duplicate bit is inspected on every aligned record returned by the
# interval query. The MAPQ denominator includes both primary mates.
chrom19 <- rbindlist(lapply(seq_len(nrow(samples)),function(i) {
    info <- samples[i]
    target <- scanBamHeader(info$path)[[1L]]$targets["chr19"]
    where <- GenomicRanges::GRanges("chr19",IRanges::IRanges(1L,unname(target)))
    d <- as.data.table(scanBam(info$path,param=ScanBamParam(which=where,what=fields[-1]))[[1]])
    mapped <- d[bitwAnd(flag,2308L)==0L]
    one <- mapped[bitwAnd(flag,64L)!=0L]
    out <- one[,.(file=info$file,n=.N,maxTLEN=max(abs(isize)),above500=sum(abs(isize)>500),
             full=mean(qwidth %in% c(100,101,150,151)),len36=mean(qwidth==36L),
             len35=mean(qwidth==35L),len37=mean(qwidth==37L),maximum=max(qwidth))]
    out[,`:=`(primary=nrow(mapped),high=sum(mapped$mapq>=10L),low=mean(mapped$mapq<10L),
             dupflag=sum(bitwAnd(d$flag,1024L)!=0L),not_proper=sum(bitwAnd(mapped$flag,2L)==0L))]
    out
}))
print(chrom19)
write_precise(chrom19,file.path(out,"chr19.tsv"))

# 92r1.3  Repeat with every read 1 in all chromosome groups --------------
# Keep X/Y, mitochondria and other scaffolds separate. The whole-genome
# ratio is a ratio of counts, not a chromosome-weighted mean.
profile <- function(path) {
    file <- BamFile(path,yieldSize=400000L,index=character())
    open(file)
    on.exit(close(file))
    param <- ScanBamParam(what=c("flag","rname","mapq"))
    rows <- list()
    repeat {
        a <- scanBam(file,param=param)[[1L]]
        if (!length(a$flag)) break
        use <- bitwAnd(a$flag,64L)!=0L & bitwAnd(a$flag,2308L)==0L
        name <- as.character(a$rname[use])
        type <- fcase(grepl("^chr[0-9]+$",name),"auto",name %in% c("chrX","chrY"),"XY",
                      name=="chrM","M",default="other")
        x <- data.table(group=type,low=a$mapq[use]<10L)
        rows[[length(rows)+1L]] <- x[,.(n=.N,low_n=sum(low)),by=group]
    }
    counts <- rbindlist(rows)[,.(n=sum(n),low_n=sum(low_n)),by=group]
    counts <- rbind(counts,counts[,.(group="all",n=sum(n),low_n=sum(low_n))])
    counts[,`:=`(weight=n/n[group=="all"],fraction=low_n/n)]
    counts
}
exact <- rbindlist(lapply(seq_len(nrow(samples)),function(i) {
    cat(format(Sys.time()),"all primary read 1",samples$lib[i],"\n")
    cbind(file=samples$file[i],profile(samples$path[i]))
}))
print(exact)
write_precise(exact,file.path(out,"genome.tsv"))
cat("Saved all three windows and both subsamples in",out,"\n")
