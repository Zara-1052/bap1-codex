# 92_provenance/marker_tracks.R
# Original raw-track names matter. Two H3K27me3 control names occur in
# both collections but represent different files. Keep the directory
# and its short identifier with every measurement.
source("92_provenance/region_markers.R")

track_registry <- function(folder) {
    plotted <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[
        stage=="adult" & mark %in% c("ub","me3","ac","atac") & role=="primary",
        .(source="plotted",file=basename(path),path,track)]
    pairs <- function(marker) paste0(marker,1:2)
    old <- c(paste0("IgG_aligned_reads_",c("ctrl","mut")),pairs("H2AK119ubP12ctrl"),
          pairs("H2AK119ubOldCtrl"),pairs("H3K27me3ctrl"),pairs("H3K27me1ctrl"),pairs("H3K9me3ctrl"),
          pairs("H3K4me1ctrl"),pairs("H3K4me3ctrl"),pairs("H3K27acCtrl"),pairs("H3K9acCtrl"),"SUZ12","EZH2")
    reference <- data.table(source="earlier",file=paste0(old,".bw"))
    reference[,path:=file.path(folder,file)]
    all <- rbind(plotted,reference,fill=TRUE)
    all[,id:=paste(source,sub("[.]bw$","",file),sep="_")]
    stopifnot(!anyDuplicated(all$id),all(file.exists(all$path)))
    all
}

# Integrate the stored heights over arbitrary zero-based, half-open
# regions. The minimum and maximum clip a BigWig run crossing an edge.
window_signal <- function(runs,lo,hi) {
    stopifnot(lo>=0,hi>lo)
    touched <- which(runs$end>lo & runs$start<hi)
    if (!length(touched)) return(0)
    bases <- pmin(runs$end[touched],hi)-pmax(runs$start[touched],lo)
    sum(bases*runs$value[touched])
}
