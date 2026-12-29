# 92_provenance/section_92l2_peak_sources.R
# Which control peak sets exclude the loci marked by the Cre transgene?
# Unit  complete BED interval in a library, consensus or published DiffBind overlay
# Inputs  lab per-library BEDs, shared consensus copies, three transgene masks
# Outputs  92_provenance/tables/consensus/{registry,cre_peaks,copies,chromosomes,overlays}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92l2_peak_sources.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
root <- "/data2/rs_256/workdir/Func_annotation_v2"
calls <- file.path(root,"subtracted_bedfiles")
epi <- file.path(calls,"consensus/Epi")
repos <- "/data2/codex/repos"
overlay <- file.path(repos,"early-modality/data/PI/adult")
paper <- "/data2/rs_256/hic/cool/paper/reference/peaks/consensus/Epi"
out <- "92_provenance/tables/consensus"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
mask <- fread(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"),header=FALSE,
       col.names=c("chrom","start","end","region"))
genome <- c(paste0("chr",1:19),"chrX")

# 92l2.1  Keep every candidate file and the reason for excluding it --------
# Laboratory calls use several filenames for the same marker and genotype.
# Exclude early collections and zero-byte files. Keep X here to reproduce
# the peak provenance comparisons. Downstream class analyses drop X.
paths <- sort(list.files(calls,"[.]bed$",full.names=TRUE,all.files=TRUE),method="radix")
registry <- data.table(path=paths,file=basename(paths),bytes=file.size(paths))
registry[,`:=`(hidden=startsWith(file,"._"),early=grepl("P12|early|230815",file,ignore.case=TRUE))]
markers <- c(K27me3="H3K27me3",K27ac="H3K27ac",K4me3="H3K4me3",K119ub="H2AK119ub",ATAC="ATAC")
registry[,mark:=NA_character_]
for (k in names(markers)) registry[grepl(markers[k],file,fixed=TRUE),mark:=k]
registry[,genotype:=fcase(grepl("mut",file,ignore.case=TRUE),"mut",
                  grepl("ctr",file,ignore.case=TRUE),"ctrl",default="other")]
registry[,use:=!hidden & !early & bytes>0 & !is.na(mark)]
registry[,subset_extra:=!hidden & bytes>0 & grepl("H2AK119ub.*ctrl.*late|ctrl.*H2AK119ub.*late",file)]
print(registry[use==TRUE,.N,by=.(mark,genotype)])
print(registry[!use & subset_extra==TRUE,.(file,genotype)])
write_precise(registry,file.path(out,"registry.tsv"))

# 92l2.2  Mark a hit only for a shared base -------------------------------
# All chromosomes contribute to the initial row tallies. Preserve the
# DiffBind starts as recorded here. 22n compares coordinate conventions.
candidates <- list("Epi consensus"=list.files(epi,"[.]bed$",full.names=TRUE),
     "per-library call"=registry[use==TRUE,path],
     "DiffBind overlay"=file.path(overlay,paste0("K119ub_fullpeak_",c("up","down","invariant"),".bed")))
read_all <- function(path) fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
count_peaks <- function(path) {
    x <- read_all(path)
    hits <- lapply(seq_len(nrow(mask)),function(i)
       which(x$chrom==mask$chrom[i] & x$end>mask$start[i] & x$start<mask$end[i]))
    names(hits) <- mask$region
    row <- data.table(file=basename(path),total=nrow(x),chr1_19=sum(x$chrom %in% genome[1:19]),
              main=sum(x$chrom %in% genome),aligned50=sum(x$start%%50L==0L))
    row[,names(hits):=as.list(lengths(hits))]
    list(summary=row,hits=rbindlist(lapply(hits,function(ix) {
        if (length(ix)) cbind(file=basename(path),index=ix,x[ix])
    }),idcol="region"))
}
assays <- lapply(candidates,function(files) lapply(files,count_peaks))
tabulate_sets <- function(group) rbindlist(lapply(assays,function(x)
       rbindlist(lapply(x,"[[",group))),idcol="set",fill=TRUE)
summary <- tabulate_sets("summary")
overlaps <- tabulate_sets("hits")
print(summary[set=="Epi consensus",.(file,total,Math1cre_haplotype_block)])
write_precise(summary,file.path(out,"cre_peaks.tsv"))
write_precise(overlaps,file.path(out,"cre_intervals.tsv.gz"))
write_precise(summary[set=="DiffBind overlay"],file.path(out,"overlays.tsv"))
ub <- read_all(file.path(epi,"K119ub_ctrl.bed"))
chromosomes <- ub[,.(rows=.N),by=chrom]
print(chromosomes[!chrom %in% c("chrM","chrY"),sum(rows)])
write_precise(chromosomes,file.path(out,"chromosomes.tsv"))
times <- c(file.path(root,"chr6_chr8_artifacts.bed"),list.files(epi,"_ctrl[.]bed$",full.names=TRUE))
write_precise(data.table(file=basename(times),mtime=format(file.mtime(times),tz="UTC",format="%F %T")),
                       file.path(out,"mask_dates.tsv"))

# 92l2.3  Separate byte-for-byte copies from coincident interval sets -------
# Calculate checksums before comparing coordinate multiplicities. A file
# can contain extra columns or a different row order without moving peaks.
standard <- paste0(c("K27me3","K27ac","K119ub"),"_ctrl.bed")
copies <- data.table(original=c(file.path(epi,standard),file.path(epi,"K119ub_ctrl.bed"),
          file.path(overlay,paste0("K119ub_fullpeak_",c("up","down"),".bed"))),
       alternate=c(file.path(paper,standard),file.path(repos,"emseq-repo/data/diffbind/K119ub_ctrl.bed"),
          file.path(calls,"consensus/adult_DPA/fullpeak_summits",
                    paste0("adult_H2AK119ub_fullpeak_",c("up","down"),".bed"))))
copies[,`:=`(md5_a=unname(tools::md5sum(original)),md5_b=unname(tools::md5sum(alternate)))]
copies[,identical:=md5_a==md5_b]
missing <- list()
for (i in seq_len(nrow(copies))) {
    x <- read_all(copies$original[i])
    y <- read_all(copies$alternate[i])
    key <- c("chrom","start","end")
    delta <- rbindlist(list(original=fsetdiff(x,y,all=TRUE),alternate=fsetdiff(y,x,all=TRUE)),idcol="side")
    if (nrow(delta)) missing[[i]] <- cbind(pair=i,delta)
    copies[i,`:=`(original_rows=nrow(x),alternate_rows=nrow(y),disagreements=nrow(delta))]
}
print(copies[,.(file=basename(original),identical,original_rows,alternate_rows,disagreements)])
write_precise(copies,file.path(out,"copies.tsv"))
write_precise(rbindlist(missing),file.path(out,"coordinate_differences.tsv.gz"))
cat("Saved",nrow(summary),"file summaries and",nrow(overlaps),"Cre-region overlaps in",out,"\n")
