# 90_genotype/juicer.R
# The Python library hicstraw decodes .hic blocks. Return every raw record
# to R, including missing counts and contacts that fail our distance tests.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
reticulate::use_python(Sys.getenv("MARINER_PYTHON","/data2/codex/work/environments/mariner_env/bin/python"),required=TRUE)
straw <- reticulate::import("hicstraw")
decoder <- reticulate::py_run_string("
def pixel_table(zoom,x0,x1,y0,y1):
    import numpy as np
    records = zoom.getRecords(x0,x1,y0,y1)
    return np.asarray([(r.binX,r.binY,r.counts) for r in records],dtype=float).reshape(-1,3)
",local=TRUE)
chrom_sizes <- function(map) {
    entries <- map$getChromosomes()
    setNames(vapply(entries,function(c)c$length,0),vapply(entries,function(c)c$name,""))
}
observed <- function(map,chr1,chr2=chr1,width=1000L) {
    if (!width %in% map$getResolutions()) stop("Unavailable resolution ",width)
    map$getMatrixZoomData(chr1,chr2,"observed","NONE","BP",as.integer(width))
}
pixels <- function(zoom,x0,x1,y0,y1) {
    # The decoder takes inclusive right endpoints. All R inputs are BED.
    z <- decoder$pixel_table(zoom,as.integer(x0),as.integer(x1-1),as.integer(y0),as.integer(y1-1))
    data.table(x=z[,1],y=z[,2],n=z[,3])
}

# A square around an anchor can include both orientations. Each stored
# cis pixel contributes two ends, except the diagonal, which has one.
contact_ends <- function(p) {
    p <- p[is.finite(n)]
    rbind(p[,.(a=x,b=y,n)],p[x!=y,.(a=y,b=x,n)])
}
bin_totals <- function(p,lo,hi) {
    z <- p[,.(ends=sum(n)),by=a]
    starts <- seq(lo,hi-1000L,by=1000L)
    index <- match(starts,z$a)
    fifelse(is.na(index),0,z$ends[index])
}

# Coverage for all 25 bins at Bap1 or an identically shaped control.
# The partner interval extends 10 Mb beyond each EDGE of the block.
# Contacts with both ends inside the block are excluded.
outside_ends <- function(zoom,size,lo) {
    hi <- lo+25000L
    left <- max(0,lo-1e7)
    right <- min(size,hi+1e7)
    ends <- contact_ends(pixels(zoom,lo,hi,left,right))
    use <- ends[a>=lo & a<hi & b>=left & b<right & (b<lo | b>=hi)]
    bin_totals(use,lo,hi)
}
