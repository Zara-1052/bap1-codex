# 39_trans/maps.R
# Read the 100 kb merged maps without changing the order in the upper
# triangle. The depth-matching simulation draws in precisely this order.
suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
source("shared/precision.R")
setDTthreads(1L)
hic_root <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool")
development <- file.path(hic_root,"exploratory/polycomb_loops_development")
paper_reference <- file.path(hic_root,"paper/reference")
autosomes <- paste0("chr",1:19)
samples <- data.table(age = rep(c("adult","P13"), each = 2L),
                      group = rep(c("ctrl","mut"),2L))
samples[, id := paste(age,group,sep = "_")]
samples[, path := file.path(hic_root,"cooltools/mark_saddle",age,"data/coolers",paste0(group,"_100kb.cool"))]
out <- "39_trans/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)

# For a long replay, select complete maps by their identifiers. No
# summary is calculated until all its contributing maps are present.
chosen_maps <- function(ids = samples$id) {
    want <- strsplit(Sys.getenv("HIC_TRANS_MAPS",""),",",fixed = TRUE)[[1L]]
    if (!length(want)) return(ids)
    stopifnot(!anyDuplicated(want), all(want %in% ids))
    want
}

# One-based R indices are retained in memory. Exports use explicit
# zero-based Cooler IDs or half-open genomic coordinates.
map_bins <- function(file,resolution = 100000L) {
    source <- cooler_index(file,resolution)
    chromosome <- source$chromosomes[cooler_values(file[["bins/chrom"]]) + 1L]
    x <- data.table(bin_id = seq_along(chromosome) - 1L, chrom = chromosome,
                    start = as.integer(cooler_values(file[["bins/start"]])),
                    end = as.integer(cooler_values(file[["bins/end"]])),
                    weight = cooler_values(file[["bins/weight"]]))
    x[, `:=`(mid = (start + end) %/% 2L, bin = start %/% resolution,
             autosome = chrom %in% autosomes, chromosome = match(chrom,autosomes))]
    stopifnot(!anyDuplicated(x,by = c("chrom","bin")),all(x$end - x$start <= resolution))
    x
}
map_chunks <- function(file, size = 2000000L) {
    n <- as.integer(reticulate::py_to_r(file$attrs[["nnz"]]))
    start <- seq.int(0L,n-1L,by = size)
    data.table(start,end = pmin(start+size,n))
}
pixel_chunk <- function(file, chunk) {
    take <- function(name) as.integer(cooler_values(file[[name]],chunk$start,chunk$end))
    i <- take("pixels/bin1_id") + 1L
    j <- take("pixels/bin2_id") + 1L
    count <- take("pixels/count")
    stopifnot(all(i <= j),all(count > 0L),length(i) == chunk$end - chunk$start)
    list(i = i, j = j, count = count)
}
# Preserve the projection onto both endpoints, including two incidences
# on the same bin for diagonal pixels. Values can exceed 32-bit totals.
weighted_counts <- function(index, value, size) {
    output <- numeric(size)
    if (!length(index)) return(output)
    tab <- rowsum(as.numeric(value), index, reorder = FALSE)
    output[as.integer(rownames(tab))] <- tab[,1]
    output
}
