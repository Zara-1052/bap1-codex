# 92_provenance/section_92h1_public_tracks.R
# Which fragment measurements would identify a plotted H3K27me3 library?
# Unit  autosomal fragment in one adult public H3K27me3, H3K27ac or H2AK119ub run
# Inputs  public runs from 20a, retained fragment tables, 02a track labels, two control BEDs
# Outputs  92_provenance/tables/identity/{public,plotted,genome,peaks_*}.tsv and
#          public_profiles/*.rds with counts before and after quality and duplicate filters
# Working directory  research/R. Rscript 92_provenance/section_92h1_public_tracks.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/formats.R")
source("shared/intervals.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "92_provenance/tables/identity"
folder <- file.path(out,"public_profiles")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
genome <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE,select=1:2,
                col.names=c("chrom","length"))
genome <- genome[match(mouse_autosomes,chrom)]
marks <- c(me3="H3K27me3",ac="H3K27ac",ub="H2AK119ub")
focus <- Sys.getenv("AUDIT_TRACK_RUNS","")

# 92h1.1  Separate the two sets of labels before inferring any match -------
# The number on a plotted track gives a candidate name. All public
# profiles for the mark remain eligible, including the other genotype.
plotted <- tracks[stage=="adult" & role=="primary" & mark %in% names(marks)]
plotted[,`:=`(file=basename(path),assay=marks[mark],short=paste0(condition,replicate))]
plotted[,assumed:=paste0(assay,"Late",ifelse(condition=="ctrl","Ctrl","Mut"),replicate)]
samples <- public[public_name %in% plotted$assumed,
          .(run=run_accession,library=public_name,date=collection_date)]
samples[,mark:=plotted$mark[match(library,plotted$assumed)]]
samples[,genotype:=ifelse(grepl("Ctrl",library),"ctrl","mut")]
samples[,path:=file.path(work,"retained",ifelse(mark=="me3","opus/fragments_me3_adult","fragments"),
                         paste0(run,".parquet"))]
stopifnot(nrow(samples)==30L,!anyDuplicated(samples$run),!anyDuplicated(samples$library),
          setequal(samples$library,plotted$assumed),all(file.exists(samples$path)))
print(samples[,.(libraries=.N,collections=uniqueN(date)),by=.(mark,genotype)])
write_precise(samples,file.path(out,"public.tsv"))
write_precise(plotted,file.path(out,"plotted.tsv"))
write_precise(genome,file.path(out,"genome.tsv"))
peaks <- list(me3=read_bed(file.path(epi,"K27me3_ctrl.bed")),
              ac=read_bed(file.path(epi,"K27ac_ctrl.bed")))
for (k in names(peaks)) write_precise(peaks[[k]],file.path(out,paste0("peaks_",k,".tsv")))

# 92h1.2  Count the contribution of an entire fragment to each 200 bp bin -
# A fragment [s,e) contributes max(0,x-s)-max(0,x-e) bases up to x.
# Evaluate this at bin boundaries. Discard the trailing partial bin.
span_profile <- function(starts,ends,n) {
    edges <- (0:(n%/%200L))*200
    integral <- function(coordinates) {
        ordered <- sort(as.numeric(coordinates),method="radix")
        k <- findInterval(edges,ordered)
        edges*k-c(0,cumsum(ordered))[k+1L]
    }
    total <- diff(integral(starts)-integral(pmin(ends,n)))
    stopifnot(all(total>=0),sum(total)==sum(pmax(0,pmin(ends,max(edges))-starts)))
    total/200
}

# 92h1.3  Give each historical test its own observation -------------------
# Peak means and the single-chromosome tests used unique fragments with
# MAPQ at least 30. The later 1 kb test on chr1–10 used every fragment.
# A midpoint at a BED end belongs outside the peak. On even-length
# fragments this definition selects the right central base.
fragment_evidence <- function(info) {
    f <- as.data.table(read_parquet(info$path,c("ch","left","span","mapq")))
    stopifnot(all(f$ch %in% 1:19),all(f$span>0),all(f$left>=0))
    by_chr <- vector("list",10L)
    totals <- list()
    peak <- if (info$mark=="ub") NULL else peaks[[info$mark]]
    inside <- integer(if (is.null(peak)) 0L else nrow(peak))
    pileup <- coarse <- NULL
    for (i in 1:19) {
        chr <- genome$chrom[i]
        n <- genome$length[i]
        x <- f[ch==i]
        midpoint <- x$left+x$span%/%2L
        if (i<=10L) by_chr[[i]] <- tabulate(midpoint%/%1000L+1L,nbins=n%/%1000L)
        if (info$mark=="ub") {
            totals[[i]] <- data.table(chrom=chr,raw=nrow(x),q30=NA_integer_,unique_q30=NA_integer_)
            next
        }
        good <- x[mapq>=30]
        keep <- !duplicated(as.numeric(good$left)*65536+good$span)
        stopifnot(all(good$span<65536L))
        y <- good[keep]
        totals[[i]] <- data.table(chrom=chr,raw=nrow(x),q30=nrow(good),unique_q30=nrow(y))
        mid <- sort(y$left+y$span%/%2L,method="radix")
        j <- which(peak$chrom==chr)
        inside[j] <- site_bounds(mid,peak$start[j],peak$end[j])$n
        if (info$mark=="me3" && i==18L) pileup <- span_profile(y$left,y$left+y$span,n)
        if (info$mark=="me3" && i==19L) coarse <- tabulate(mid%/%10000L+1L,nbins=n%/%10000L)
    }
    list(totals=rbindlist(totals),peaks=inside,chr18_200bp=pileup,chr19_10kb=coarse,
         chr1_10_1kb=unlist(by_chr,use.names=FALSE))
}
# Start with one H3K27me3 run. The optional IDs select individual files
# when repeating a particular library measurement.
jobs <- if (nzchar(focus)) samples[run %in% strsplit(focus,",",fixed=TRUE)[[1]]] else samples
stopifnot(nrow(jobs)>0)
for (i in seq_len(nrow(jobs))) {
    info <- jobs[i]
    cat(format(Sys.time()),info$library,info$run,info$date,"\n")
    result <- fragment_evidence(info)
    print(result$totals[chrom %in% c("chr1","chr18","chr19")])
    saveRDS(result,file.path(folder,paste0(info$run,".rds")))
    invisible(gc(FALSE))
}
cat("Saved",nrow(jobs),"profiles under",folder,"\n")
