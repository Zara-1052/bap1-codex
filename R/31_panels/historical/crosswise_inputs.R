# 31_panels/historical/crosswise_inputs.R
# The overlap archive stores deparsed GRanges constructor arguments,
# not an R object containing every trial. Read only the literal flanking
# positions, widths and chromosome runs. No stored constructor is run.
source("31_panels/panel_intervals.R")
source("shared/precision.R")
parent <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap")
runs <- file.path(parent,"runs")
out <- "31_panels/historical/crosswise"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
rna <- "65_histones/04_overlap/tables"
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
sizes <- fread(file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/peaks/mm10.chrom.sizes"),
               header=FALSE,col.names=c("chrom","length"))
genome <- sizes[match(autosomes,chrom),.(chrom,start=0L,end=length)]
stopifnot(all(genome$chrom==autosomes))
clean <- as_bed(GenomicRanges::setdiff(as_ranges(genome),as_ranges(mask)))
bp <- function(d) sum(as.numeric(d$end-d$start))

read_positions <- function(lines) {
    if (identical(lines,"NULL")) return(NULL)
    expression <- parse(text=lines,keep.source=FALSE)
    stopifnot(length(expression)==1L, identical(expression[[1L]][[1L]],as.name("list")))
    literal <- function(x) {
        if (is.atomic(x)) return(x)
        stopifnot(is.call(x),all(all.names(x)%in%c("c",":","structure","character")))
        eval(x,baseenv())
    }
    items <- as.list(expression[[1L]])[-1L]
    lapply(items,function(item) {
        fields <- as.list(item)
        sequence <- as.list(fields$seqnames)
        intervals <- as.list(fields$ranges)
        chr <- rep(as.character(literal(sequence$values)),literal(sequence$lengths))
        start <- literal(intervals$start)-1L
        end <- start+literal(intervals$width)
        stopifnot(length(start)==length(chr),length(start)==length(end),
                  all(chr%in%autosomes),all(end>start))
        data.table(chrom=chr,start,end)
    })
}
# The source distinguishes a region count from the number of bases
# after merging. A sample with too many regions cannot be resampled
# without replacement even if all its bases fit within the union.
space_summary <- function(query,space) {
    n <- vapply(query,nrow,1L)
    mass <- vapply(query,bp,0)
    N <- if (is.null(space)) NA_integer_ else nrow(space)
    available <- if (is.null(space)) bp(clean) else bp(merge_bed(space))
    data.table(query=names(n),n,raw_bp=mass,N=N,available_bp=available,
          oversized=if (is.null(space)) FALSE else n>N,
          small=if (is.null(space)) FALSE else N<3*n)
}
