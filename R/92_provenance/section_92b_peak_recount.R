# 92_provenance/section_92b_peak_recount.R
# Are the early chromatin estimates sensitive to which mate defines quality?
# Unit  unique autosomal fragment midpoint per control adult H3K27ac peak
# Inputs  91b paired measurements, 22a control classes, 22d peaks and library IDs
# Outputs  92_provenance/tables/time/per_library/*.rds for assembly in 92b2
# Working directory  research/R. Rscript 92_provenance/section_92b_peak_recount.R

source("91_alignment/paired_reads.R")
source("22_ubiquitin/temporal_effects.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/time"
folder <- file.path(out,"per_library")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
peaks <- fread(file.path(root,"ac_elements.tsv"))
keys <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))
samples <- keys[mark %in% c("ub","ac"),.(name=library,mark,age=stage,genotype,date)]
registry <- fread("91_alignment/tables/alignments.tsv")
early <- samples[age=="P12"]
early[registry,on=.(name=sample),id:=i.lib]
stopifnot(nrow(early)==16,!anyNA(early$id),!anyDuplicated(early$id))
focus <- Sys.getenv("AUDIT_TIME_IDS","")
chroms <- paste0("chr",1:19)

# 92b.1  Count a half-open interval from its interleaved edges --------------
# The assay in chapter 22 uses the number of sorted midpoints preceding
# each edge. Here an odd number of preceding edges places the midpoint
# inside a peak. This is valid only for nonoverlapping peaks.
intervals <- lapply(chroms,function(chr) {
    sites <- peaks[chrom==chr][order(start)]
    edges <- as.vector(rbind(sites$start,sites$end))
    if (is.unsorted(edges)) {print(sites[which(diff(edges)<0)[1]%/%2+1L]);stop("Overlapping peaks")}
    list(id=sites$id,edges=edges,lab=as.raw(readRDS(file.path(root,"labels",paste0(chr,".rds")))$lab))
})
print(head(peaks))
assign <- function(index,midpoints) {
    if (!is.unsorted(midpoints)) mid <- midpoints else mid <- sort(midpoints,method="radix")
    pos <- findInterval(mid,index$edges)
    inside <- pos%%2L==1L
    n <- tabulate((pos[inside]+1L)%/%2L,nbins=length(index$id))
    # Compare the two searches on every interval. Count readable genome
    # depth separately. Peak midpoints need not be in readable bins here.
    before <- findInterval(index$edges-1L,mid)
    stopifnot(all(n==before[seq(2L,length(before),by=2L)]-before[seq(1L,length(before),by=2L)]))
    bins <- pmin(mid%/%50L+1L,length(index$lab))
    list(sites=setNames(n,index$id),total=sum(as.integer(index$lab[bins])<7L))
}

# 92b.2  Quality on mate 1, both mates, or the positive-TLEN mate -----------
# Apply the threshold before collapsing identical (chromosome,left,span).
# The half-pair comparison also requires read 1 to have positive TLEN.
measure <- function(id) {
    x <- as.data.table(read_parquet(paired_path(id),c("ch","left","span","mq1","mq2","tlen_pos")))
    x <- x[ch<=19L & span>0L]
    setorder(x,ch,left,span)
    bounds <- findInterval(0:19,x$ch)
    methods <- c("half","fixed","pair_min","left_mate")
    totals <- setNames(numeric(length(methods)),methods)
    counts <- matrix(0L,nrow(peaks),length(methods),dimnames=list(peaks$id,methods))
    for (j in seq_along(chroms)) {
        p <- x[seq.int(bounds[j]+1L,bounds[j+1L])]
        coordinate <- as.numeric(p$left)*65536+p$span
        mid <- p$left+p$span%/%2L
        keep <- list(half=p$tlen_pos==1L & p$mq1>=30L,
                     fixed=p$mq1>=30L,pair_min=pmin(p$mq1,p$mq2)>=30L,
                     left_mate=ifelse(p$tlen_pos==1L,p$mq1,p$mq2)>=30L)
        for (version in methods) {
            retained <- which(keep[[version]])
            unique_edges <- retained[!duplicated(coordinate[retained])]
            result <- assign(intervals[[j]],mid[unique_edges])
            counts[names(result$sites),version] <- result$sites
            totals[version] <- totals[version]+result$total
        }
    }
    cat(format(Sys.time()),id,"readable",totals,"\n")
    list(counts=counts,totals=totals)
}
if (nzchar(focus)) early <- early[id %in% strsplit(focus,",",fixed=TRUE)[[1]]]
stopifnot(nrow(early)>0)
for (i in seq_len(nrow(early))) {
    result <- measure(early$id[i])
    saveRDS(result,file.path(folder,paste0(early$name[i],".rds")))
    print(head(result$counts,3))
    invisible(gc(FALSE))
}
cat("Saved",nrow(early),"new midpoint counts in",folder,"\n")
