# 91_alignment/peak_calling.R
# Filter paired fragments, preserving the physical template until
# calling peaks. Input order is the order of occurrence in 91b.
source("91_alignment/paired_reads.R")
primary <- paste0("chr",c(1:19,"X","Y"))
peak_dir <- "91_alignment/tables/recall"
dir.create(peak_dir,recursive=TRUE,showWarnings=FALSE)
read_templates <- function(id) {
    x <- as.data.table(read_parquet(paired_path(id),c("ch","left","span","mq1","mq2")))
    x <- x[ch<=21L]
    x[,quality:=pmin(mq1,mq2)]
    stopifnot(all(x$span>0 & x$span<65535L),all(x$left>=0 & x$left<2^28))
    # Stable sorting on chromosome and start preserves the source order
    # among tied left endpoints. This matters for random row subsampling.
    setorder(x,ch,left)
    x[,.(ch=as.integer(ch),left=as.integer(left),span=as.integer(span),quality)]
}
choose_templates <- function(x,strategy) {
    min_quality <- if (strategy %in% c("Q10","Q10D")) 10L else 0L
    use <- x[quality>=min_quality]
    if (strategy %in% c("D","Q10D")) use <- unique(use,by=c("ch","left","span"))
    use
}
# Three-column paired BED. Use base 0 on the left and an excluded end.
write_bedpe <- function(records,path) {
    fwrite(records[,.(chrom=primary[ch],start=left,end=left+span)],path,
           sep="\t",col.names=FALSE,quote=FALSE)
    invisible(path)
}
