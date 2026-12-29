# 39_trans/section_39s2_nonanchor_baseline.R
# Do other strong pixels show a similar mutant loss?
# Unit  a full-depth adult trans pixel with at least ten reads across genotypes
# Inputs  39p2 merged 100 kb maps, 39r1 anchor states and 39s1 measurement rule
# Outputs  39_trans/tables/{baseline_pixels.rds,baseline_support.tsv,
#          baseline_estimates.tsv,baseline_by_chunk.tsv}
# Working directory  research/R. Rscript 39_trans/section_39s2_nonanchor_baseline.R

source("39_trans/maps.R")
source("39_trans/pooled_counts.R")
sites <- fread(file.path(out,"anchor_states.tsv.gz"))
maps <- readRDS(file.path(out,"source_bins.rds"))
totals <- fread(file.path(out,"chromosome_expected.tsv"))
thresholds <- c(10L,15L,20L,25L)

# 39s2.1  Query both raw maps at the same 100 kb coordinates --------------
# At a pooled count of ten, at least one library provides five or more.
# Keep this union first and retrieve the other count even if it was zero.
# Work on complete blocks of the lower-indexed endpoint.
candidate_cells <- function() {
    files <- lapply(samples[age=="adult",path],open_cooler)
    on.exit(invisible(lapply(files,function(f) f$close())))
    indices <- lapply(files,cooler_index,bin_bp=100000L)
    blocks <- seq.int(0L,nrow(sites)-1L,by=128L)
    b <- maps$adult_ctrl
    n <- nrow(b)
    stopifnot(identical(b$chrom,maps$adult_mut$chrom),identical(b$bin,maps$adult_mut$bin))
    select <- function(k,lo,hi) {
        pos <- indices[[k]]$first_pixel
        p <- pixel_chunk(files[[k]],list(start=pos[lo+1L],end=pos[hi+1L]))
        valid <- b$autosome[p$i] & b$autosome[p$j] & b$chrom[p$i]!=b$chrom[p$j]
        key <- (p$i[valid]-1L)*n + (p$j[valid]-1L)
        list(key=key,count=p$count[valid],high=key[p$count[valid]>=5L])
    }
    retrieve <- function(x,key) {
        value <- x$count[match(key,x$key)]
        value[is.na(value)] <- 0L
        value
    }
    cells <- support <- list()
    for (k in seq_along(blocks)) {
        lo <- blocks[k]
        hi <- min(n,lo+128L)
        ctrl <- select(1L,lo,hi)
        mut <- select(2L,lo,hi)
        key <- union(ctrl$high,mut$high)
        x <- data.table(i=key%/%n,j=key%%n,c_ctrl=retrieve(ctrl,key),c_mut=retrieve(mut,key))
        keep <- x$c_ctrl+x$c_mut>=10L
        cells[[k]] <- x[which(keep)]
        support[[k]] <- data.table(first=lo,past=hi,ctrl_high=length(ctrl$high),
                        mut_high=length(mut$high),candidates=length(key),pooled10=sum(keep))
        if (k%%40==0L) cat("Pooled counts through",hi,"left endpoints\n")
    }
    list(cells=rbindlist(cells),support=rbindlist(support))
}
candidate <- candidate_cells()
print(candidate$support[,lapply(.SD,sum),.SDcols=3:6])
write_precise(candidate$support,file.path(out,"baseline_by_chunk.tsv"))

# 39s2.2  Mask any overlapping bin, then classify by anchor status --------
# The non-anchor comparison used interval overlap, not the 7C midpoint
# mask. Also retain the wider exclusion from the later contact study.
mask <- function(end8) {
    with(sites,(chrom=="chr6" & end>64725000L & start<64735000L) |
               (chrom=="chr8" & end>49660000L & start<49835000L) |
               (chrom=="chr8" & end>30000000L & start<end8))
}
original <- mask(43000000L)
expanded <- mask(72000000L)
x <- candidate$cells
x[, `:=`(masked=original[i+1L] | original[j+1L],wide=expanded[i+1L] | expanded[j+1L],
         anchor_bins=sites$adult_anchor[i+1L]+sites$adult_anchor[j+1L])]
saveRDS(x,file.path(out,"baseline_pixels.rds"))
x <- pooled_values(x,maps,totals)
support <- x[, .N,by=.(valid,masked,wide,anchor_bins)]
write_precise(support,file.path(out,"baseline_support.tsv"))

# 39s2.3  Compare high-count trans pixels inside and outside the panel ----
results <- list()
for (version in c("masked","wide")) {
    for (t in thresholds) {
        for (ends in c(0L,2L)) {
            selected <- x[valid==TRUE & get(version)==FALSE & anchor_bins==ends & pooled>=t]
            name <- if (ends==0L) "neither bin an anchor" else "both bins anchors"
            results[[length(results)+1L]] <- cbind(data.table(mask=version,set=name,pooled_min=t),
                                                  summary_values(selected))
        }
    }
}
effects <- rbindlist(results)
print(effects)
write_precise(effects,file.path(out,"baseline_estimates.tsv"))
cat("Saved count-matched adult baselines in",out,"\n")
