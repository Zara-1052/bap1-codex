# 39_trans/section_39w2_zhao_pixels.R
# How often does each eligible bin contact each other chromosome and panel?
# Unit  one raw upper-triangle pixel in a 100 kb library
# Inputs  39w1 design and fourteen Coolers
# Outputs  39_trans/tables/zhao/pixels/ with per-library margins and paired totals
# Working directory  research/R. Rscript 39_trans/section_39w2_zhao_pixels.R
# Set BAP1_WORKERS for parallel libraries or HIC_TRANS_MAPS for specific IDs.

source("39_trans/maps.R")
folder <- "39_trans/tables/zhao"
out <- file.path(folder,"pixels")
dir.create(out,showWarnings=FALSE)
design <- readRDS(file.path(folder,"design.rds"))
bins <- design$bins
fraction <- design$fraction
samples <- design$samples
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
pairs <- data.table(source=c("enh","enh_clean","gene","gene_clean","enh","lab"),
                    target=c("enh","enh_clean","gene","gene_clean","gene","lab"))
pairs[,panel := paste(source,target,sep="x")]
pair_touch <- rowSums(fraction)>0
chrom <- bins$chromosome
n <- nrow(bins)
print(pairs)

# 39w2.1  Add per-bin totals on raw and multiplicatively balanced scales
# The index gives the partner chromosome first and the focal bin second.
# Keep both directions of each trans contact, including cross-panel
# contacts. A diagonal count enters genomic coverage just once.
accumulate <- function(table,index,values) {
    if (!length(index)) return(table)
    block <- rowsum(values,index,reorder=FALSE)
    i <- as.integer(rownames(block))
    table[i,] <- table[i,,drop=FALSE]+block
    table
}
# 39w2.2  Panel weights are fractions of genomic bins, not binary labels
# For each ordered pair f, g use f on the first end and g on the second,
# then swap the ends. The enhancer-by-gene total need not be symmetric.
panel_sums <- function(left,right,signal) {
    observed <- matrix(0,19L*19L,2L*nrow(pairs))
    if (!length(left)) return(observed)
    for (side in 1:2) {
        i <- if (side==1L) left else right
        j <- if (side==1L) right else left
        ai <- chrom[i]+19L*(chrom[j]-1L)
        f <- fraction[i,pairs$source,drop=FALSE]
        g <- fraction[j,pairs$target,drop=FALSE]
        amounts <- cbind(signal[,1L]*f*g,signal[,2L]*f*g)
        observed <- accumulate(observed,ai,amounts)
    }
    observed
}

# 39w2.3  Keep primary, ENCODE and Cre-only masks in the same pixel pass
# The downsampled maps use the common masks intersected with their own
# finite positive weights. The verifier additionally measured totals to
# enhancer windows per partner chromosome and genome-wide coverage.
measure_zhao <- function(id) {
    record <- samples[library==id]
    h <- open_cooler(record$file)
    on.exit(h$close())
    w <- design$weights[,id]
    keep <- lapply(design$valid,function(x) x & is.finite(w) & w>0)
    R <- lapply(keep,function(x) matrix(0,n*19L,2L))
    O <- lapply(keep,function(x) matrix(0,19L*19L,2L*nrow(pairs)))
    Pe <- matrix(0,n*19L,2L)
    coverage <- numeric(n)
    cis_by_chrom <- setNames(numeric(3),c("chrX","chr19","chrY"))
    quality <- c(total=0,pixels=0,cis_auto=0,trans_auto=0,trans_pixels=0,y_touch=0,
                 raw_vcis=0,bal_vcis=0,raw_vtrans=0,bal_vtrans=0)
    code <- match(bins$chrom,unique(bins$chrom))
    y <- bins$chrom=="chrY"
    chunks <- map_chunks(h)
    for (k in seq_len(nrow(chunks))) {
        d <- pixel_chunk(h,chunks[k])
        a <- d$i
        b <- d$j
        same <- code[a]==code[b]
        auto <- bins$autosome[a] & bins$autosome[b]
        cross <- auto & !same
        covered <- a!=b
        coverage <- coverage+weighted_counts(a,d$count,n)+weighted_counts(b[covered],d$count[covered],n)
        for (chr in names(cis_by_chrom)) {
            use <- same & code[a]==match(chr,unique(bins$chrom))
            cis_by_chrom[chr] <- cis_by_chrom[chr]+sum(d$count[use])
        }
        eligible <- keep$merged[a] & keep$merged[b]
        local <- which(same & eligible)
        far <- which(!same & eligible)
        quality <- quality+c(sum(d$count),length(a),sum(d$count[auto & same]),sum(d$count[cross]),
            sum(cross),sum(d$count[y[a]|y[b]]),sum(d$count[local]),sum(d$count[local]*w[a[local]]*w[b[local]]),
            sum(d$count[far]),sum(d$count[far]*w[a[far]]*w[b[far]]))
        i <- a[cross]
        j <- b[cross]
        raw <- d$count[cross]
        values <- cbind(raw,bal=raw*w[i]*w[j])
        left <- i+n*(chrom[j]-1L)
        right <- j+n*(chrom[i]-1L)
        touch <- pair_touch[i] & pair_touch[j]
        for (mask in names(keep)) {
            included <- keep[[mask]][i] & keep[[mask]][j]
            amounts <- values[included,,drop=FALSE]
            by_bin <- accumulate(R[[mask]],left[included],amounts)
            R[[mask]] <- accumulate(by_bin,right[included],amounts)
            involved <- touch & included
            O[[mask]] <- O[[mask]]+panel_sums(i[involved],j[involved],values[involved,,drop=FALSE])
            if (mask=="merged") {
                x <- which(included & fraction[j,"enh"]>0)
                Pe <- accumulate(Pe,left[x],values[x,,drop=FALSE]*fraction[j[x],"enh"])
                x <- which(included & fraction[i,"enh"]>0)
                Pe <- accumulate(Pe,right[x],values[x,,drop=FALSE]*fraction[i[x],"enh"])
            }
        }
        if (k%%10L==0L) cat(id,k,"of",nrow(chunks),"blocks\n")
    }
    stopifnot(quality["pixels"]==record$pixels,quality["total"]==record$total,
              sum(R$merged[,1L])/2==quality["raw_vtrans"])
    saveRDS(list(id=id,keep=keep,R=R,O=O,Pe=Pe,coverage=coverage,cis=cis_by_chrom,
                 quality=quality,pairs=pairs),file.path(out,paste0(id,".rds")))
    cat("Saved",id,quality["trans_pixels"],"autosomal trans pixels\n")
    TRUE
}
ids <- chosen_maps(samples$library)
done <- parallel::mclapply(ids,measure_zhao,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed sample ",ids[i]," ",done[[i]])
