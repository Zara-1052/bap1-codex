# 91_alignment/section_91l4_peak_overlap.R
# How much of the laboratory signal is lost or gained when fragments are filtered?
# Unit  tested peak, any overlap of at least one bp, and nonredundant bp of overlap
# Inputs  91l1–2 peak calls, laboratory BED files and lab blacklist
# Outputs  91_alignment/tables/{peak_recall_overlap,peak_edges}.tsv and peak_hits/
# Working directory  research/R. Rscript 91_alignment/section_91l4_peak_overlap.R

suppressPackageStartupMessages({library(GenomicRanges);library(data.table)})
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
peak_dir <- file.path(out,"recall")
members <- file.path(out,"peak_hits")
dir.create(members,showWarnings=FALSE)
base <- "/data2/rs_256/workdir/Func_annotation_v2"
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
jobs <- fread(file.path(out,"alignments.tsv"))
target <- c("RING1B_260810_5_ctrl","RING1B_260810_6_mut","P12ub_ctrl1","P12ub_mut1",
            "MeCP2adult_S1ctrl1","MeCP2adult_S2mut1")

# 91l4.1  Restrict both peak sets to the same chromosome universe -----------
# BED [start,end) becomes a one-based closed GRanges interval. Subtract
# the laboratory blacklist only for a comparison with the lab's files.
records <- rbindlist(lapply(c("Ring1B_instance_3rep.csv","P12_K119ubsamples_instance.csv","MeCP2_adult_Fall2025.csv"),
                  function(s) fread(file.path(sheets,s))[,.(bamReads,Peaks)]))
jobs <- jobs[lib %in% target]
jobs[records,on=.(path=bamReads),lab:=i.Peaks]
stopifnot(nrow(jobs)==6,!anyNA(jobs$lab),all(file.exists(jobs$lab)))
bed <- function(path) fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
intervals <- function(x) {
    x <- x[grepl("^chr([0-9]+|X|Y)$",chrom)]
    GRanges(x$chrom,IRanges(x$start+1L,x$end))
}
blacklist <- reduce(intervals(bed(file.path(base,"250123blacklist.bed"))))
subtract_blacklist <- function(x) {
    # Preserve peak identity through splitting. Removing bases must not
    # merge two adjacent peaks from the same caller.
    hits <- findOverlaps(x,blacklist)
    if (!length(hits)) return(x)
    mask <- split(subjectHits(hits),queryHits(hits))
    changed <- lapply(names(mask),function(j)
           GenomicRanges::setdiff(x[as.integer(j)],blacklist[mask[[j]]]))
    sort(c(x[-as.integer(names(mask))],unlist(GRangesList(changed),use.names=FALSE)))
}
peak_set <- function(id,strategy,caller,correction=FALSE) {
    path <- file.path(peak_dir,paste0(id,"_",strategy,"_",caller,".rds"))
    d <- readRDS(path)
    intervals(if (correction) d$corrected else d$peaks)
}

# 91l4.2  Peak hits and base Jaccard have different denominators -----------
# Save each overlap decision and both union lengths before dividing.
compare <- function(a,b,name) {
    hit <- findOverlaps(a,b)
    left <- tabulate(queryHits(hit),nbins=length(a))>0
    right <- tabulate(subjectHits(hit),nbins=length(b))>0
    x <- reduce(a)
    y <- reduce(b)
    overlap <- sum(width(GenomicRanges::intersect(x,y)))
    union <- sum(width(x))+sum(width(y))-overlap
    saveRDS(list(setting=a,reference=b,hit=hit),file.path(members,paste0(name,".rds")))
    data.table(n_peaks=length(a),n_ref=length(b),overlap_bp=overlap,union_bp=union,
         bp_jaccard=overlap/union,frac_setting_peaks_hit_ref=mean(left),frac_ref_peaks_hit_setting=mean(right))
}

# 91l4.3  Compare against each F0 call and the corresponding release --------
# Repeat the entire SEACR comparison with the omitted edge records restored.
test <- function(id,caller,corrected=FALSE) {
    reference <- intervals(bed(jobs[lib==id,lab]))
    base <- peak_set(id,"F0",caller,corrected)
    prefix <- paste(id,caller,corrected,sep="_")
    rows <- list()
    rows[["F0 vs lab file"]] <- compare(subtract_blacklist(base),reference,paste0(prefix,"_lab"))
    for (s in c("Q10","D"))
        rows[[paste(s,"vs F0")]] <- compare(peak_set(id,s,caller,corrected),base,paste0(prefix,"_",s))
    result <- rbindlist(rows,idcol="setting")
    result[,`:=`(lib=id,caller=caller,corrected=corrected)]
    result
}
first <- test(target[1],"SEACR")
print(first)
rows <- list(first)
for (id in target) {
    if (startsWith(id,"MeCP2")) {
        for (caller in c("macs2","macs2q0.1","macs2broad"))
            rows[[length(rows)+1L]] <- test(id,caller)
    } else {
        if (id!=target[1]) rows[[length(rows)+1L]] <- test(id,"SEACR")
        rows[[length(rows)+1L]] <- test(id,"SEACR",TRUE)
    }
}
all <- rbindlist(rows)
edges <- merge(all[caller=="SEACR" & !corrected],all[corrected==TRUE],
               by=c("lib","caller","setting"),suffixes=c("_original","_restored"))
edges[,`:=`(delta_peaks=n_peaks_restored-n_peaks_original,
            delta_jaccard=bp_jaccard_restored-bp_jaccard_original)]
print(edges[,.(lib,setting,delta_peaks,delta_jaccard)])
print(all[caller=="macs2broad"])
write_precise(all[corrected==FALSE],file.path(out,"peak_recall_overlap.tsv"))
write_precise(edges,file.path(out,"peak_edges.tsv"))
cat("Saved individual overlap decisions in",members,"\n")
