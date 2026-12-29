# 66_noncg/section_66n2_fragment_regions.R
# Which windows count a GST fragment at an accessible center or a motif pair?
# Unit  one half-open interval in a named counting set, including each flank separately
# Inputs  66k5 matched segments and 66m1 three ATAC sign assignments
# Outputs  66_noncg/fragments/{queries.rds,metadata.tsv,alternatives.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66n2_fragment_regions.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/spatial_assays.R")
setDTthreads(1L)
out <- "66_noncg/fragments"
dir.create(out,showWarnings = FALSE)
pairs <- readRDS("66_noncg/tables/motif_matched_pairs.rds")
named <- c("main","noCG","noRepeat","noGST_peak","noCG_pad100")
keys <- c("assay","group","subset","kind")

# 66n2.1  Select high or low pilot non-CAC shifts in DNA-matched pairs
# The center and flank headings mean the CAC-rich and CTC-rich member
# of each pair in this separate comparison.
pair_rows <- list()
for (label in sort(named,method = "radix")) for (sign in c(-1L,1L)) {
    d <- pairs[subset == label & emseq_CAother == sign]
    group <- if (sign < 0L) "low" else "high"
    for (kind in c("center","flank")) {
        left <- if (kind == "center") d$CAC_start else d$CTC_start
        pair_rows[[paste(label,sign,kind)]] <- data.table(assay = "motif",group,subset = label,kind,
                                   chrom = d$chr,start = left,end = left+200L)
    }
}
motifs <- rbindlist(pair_rows)

# 66n2.2  The bothup alternative alone uses 5hmCG and 5mCG signs
# Keep the distinct center and flank intervals in all three versions.
# An overlapping pair of peaks is allowed to count one fragment twice.
element_intervals <- function(version) {
    x <- spatial_sites(version)[assay == "atac"]
    rows <- list()
    for (group in c("gain","loss","other")) {
        d <- x[direction == group]
        membership <- with(d,list(all = rep(TRUE,nrow(d)),isolated = isolated,
                 enhancer = wt_active_enh,bothup = core_hmc > 0 & core_mc > 0))
        for (label in names(membership)) {
            y <- d[membership[[label]]]
            window <- function(kind,lower,upper) data.table(assay = "ATAC",group,subset = label,kind,
                      chrom = y$chrom,start = y$center+lower,end = y$center+upper)
            rows[[paste(group,label)]] <- rbind(window("center",-200L,201L),window("flank",-2000L,-500L),
                                               window("flank",501L,2001L))
        }
    }
    rbindlist(rows)
}
tables <- windows <- list()
for (version in spatial_versions) {
    intervals <- rbind(element_intervals(version),motifs)
    summary <- intervals[,.(n_interval = .N,width = sum(end-start)),by = keys]
    setorderv(summary,keys)
    summary[, label := .I-1L]
    annotated <- summary[intervals,on = keys]
    stopifnot(nrow(annotated) == nrow(intervals),!anyNA(annotated$label),all(annotated$start < annotated$end))
    setorder(annotated,chrom,start,end)
    tables[[version]] <- summary
    windows[[version]] <- annotated[,.(chrom,start,end,label)]
}
meta <- rbindlist(tables,idcol = "version")
print(meta[subset == "bothup",.(version,group,kind,label,n_interval,width)])
write_precise(meta[version == "historical",!"version"],file.path(out,"metadata.tsv"))
write_precise(meta,file.path(out,"alternatives.tsv"))

# 66n2.3  Deduplicate the physical lookups only
# Repeated IDs in memberships preserve the original interval multiplicity.
lookup <- list()
for (ch in paste0("chr",1:19)) {
    sets <- lapply(windows,function(x) x[chrom == ch,.(start,end,label)])
    physical <- unique(rbindlist(sets)[,.(start,end)])
    setorder(physical,start,end)
    for (version in names(sets)) {
        y <- sets[[version]]
        i <- physical[y,on = c("start","end"),which = TRUE]
        stopifnot(!anyNA(i))
        y[, index := i]
    }
    lookup[[ch]] <- list(coordinates = physical,membership = sets)
}
saveRDS(list(intervals = lookup,meta = meta),file.path(out,"queries.rds"))
cat("Saved",nrow(tables$historical),"counting labels per version in",out,"\n")
