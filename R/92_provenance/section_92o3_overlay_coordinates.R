# 92_provenance/section_92o3_overlay_coordinates.R
# Which 50 bp overlay assignments change on converting one-based workbook starts?
# Unit  one autosomal 50 bp bin or contiguous region of shared class and overlay
# Inputs  92o1 workbook-linked BEDs, 22a control labels, laboratory consensus peaks
# Outputs  92_provenance/tables/overlay/{labels/,segments.rds,shifted_bins.tsv.gz,
#          territory_by_chrom.tsv,territory.tsv,intervals.bed.gz}
# Working directory  research/R. Rscript 92_provenance/section_92o3_overlay_coordinates.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/overlay"
folder <- file.path(out,"labels")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
consensus <- c(ac="K27ac",k4="K4me3",atac="ATAC",me3="K27me3",ub="K119ub")
peaks <- lapply(consensus,function(mark) read_bed(file.path(epi,paste0(mark,"_ctrl.bed"))))
keys <- fread(file.path(out,"full_peak_keys.tsv.gz"))

# 92o3.1  Correct only the interval origin, leaving the tested set fixed ----
# The nominal BED starts equal the workbook's inclusive Peak_Start.
# Convert [start,end] to [start−1,end). Never apply this a second time to
# paper/fullpeaks. The 17 additional autosomal tests absent from these
# BEDs answer a separate membership question in 31a.
selected <- keys[autosomal & in_bed]
stopifnot(all(selected$on_sheet),all(selected$cls==selected$overlay_cls),
          all(selected$start>=1L),all(selected$start-1L==selected$corrected_start))
bed <- selected[,.(chrom,start=start-1L,end,label=ifelse(cls=="invariant","below_cutoff",cls))]
setorder(bed,chrom,start,end)
fwrite(bed,file.path(out,"intervals.bed.gz"),sep="\t",col.names=FALSE,quote=FALSE)
print(selected[,.(sites=.N,aligned=sum(start%%50L==0L)),by=cls])

# 92o3.2  Replay the priority rule under both coordinate choices -----------
# Gains take priority over losses, then invariant calls. Adjacent labels
# can share a grid cell after rounding. Compare the final assignments
# rather than treating every shifted endpoint as a changed overlay.
paint <- function(intervals,n,convert) {
    overlay <- integer(n)
    for (i in 3:1) {
        d <- intervals[cls==overlay_names[i+1L],.(start,end)]
        if (convert) d[,start:=start-1L]
        overlay[overlap_bins(d,n)] <- i
    }
    overlay
}
territories <- moved <- segments <- list()
seg_start <- active_start <- 0L
for (chr in mouse_autosomes) {
    source_label <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
    n <- length(source_label$lab)
    calls <- selected[chrom==chr]
    original <- paint(calls,n,FALSE)
    corrected <- paint(calls,n,TRUE)
    mismatch <- which(source_label$ovl!=original)
    if (length(mismatch)) {
        i <- mismatch[1]
        print(data.table(chr,start=(i-1L)*bin_bp,earlier=source_label$ovl[i],now=original[i]))
        stop("Original overlay was not recovered")
    }
    shifted <- which(original!=corrected)
    moved[[chr]] <- data.table(chrom=chr,start=(shifted-1L)*bin_bp,end=shifted*bin_bp,
            cls=class_names[source_label$lab[shifted]+1L],
            old_overlay=overlay_names[original[shifted]+1L],new_overlay=overlay_names[corrected[shifted]+1L])
    stopifnot(all(shifted %in% (calls$start[calls$start%%50L==0L]%/%50L)))
    territories[[chr]] <- data.table(chrom=chr,cls=rep(class_names,each=4L),ovl=rep(overlay_names,8L),
           earlier=tabulate(source_label$lab*4L+original+1L,nbins=32L),
           bins=tabulate(source_label$lab*4L+corrected+1L,nbins=32L))

    # 92o3.3  A changed overlay can split or merge a numbered segment -----
    # Preserve all primary class codes and expression-independent labels.
    # As in 22a, number both segments and active elements globally from zero.
    hits <- lapply(peaks,function(p) overlap_bins(p[chrom==chr],n))
    region <- readable_segments(chr,source_label$lab,corrected,hits,seg_start,active_start)
    seg_start <- seg_start+nrow(region$segments)
    active_start <- active_start+region$n_elements
    segments[[chr]] <- region$segments
    source_label$historical <- original
    source_label$ovl <- corrected
    source_label$segment <- region$bin_segment
    saveRDS(source_label,file.path(folder,paste0(chr,".rds")))
    cat(format(Sys.time()),chr,length(shifted),"changed labels,",nrow(region$segments),"segments\n")
    invisible(gc(FALSE))
}
regions <- rbindlist(segments)
stopifnot(!anyDuplicated(regions$seg),all(regions$seg==seq_len(nrow(regions))-1L))
saveRDS(regions,file.path(out,"segments.rds"))
changed <- rbindlist(moved)
all <- rbindlist(territories)
territory <- all[,.(earlier=sum(earlier),bins=sum(bins),bp=sum(as.numeric(bins))*50),by=.(cls,ovl)]
stopifnot(all(territory[,sum(bins)-sum(earlier),by=cls]$V1==0L))
print(changed[,.N,by=.(old_overlay,new_overlay)])
print(changed[1])
write_precise(changed,file.path(out,"shifted_bins.tsv.gz"))
write_precise(all,file.path(out,"territory_by_chrom.tsv"))
write_precise(territory,file.path(out,"territory.tsv"))
cat("Saved",nrow(regions),"corrected segments and",nrow(changed),"changed assignments under",out,"\n")
