# Rscript verification/contacts/check_92o3.R
source("verification/contacts/compare.R")
source("22_ubiquitin/bin_annotations.R")
root <- "92_provenance/tables/overlay"
original <- "22_ubiquitin/tables"
read <- function(file) fread(file,header=FALSE,col.names=c("chrom","start","end","label"))
paper <- read("../paper/fullpeaks/adult_H2AK119ub.bed.gz")
keys <- read(file.path(root,"intervals.bed.gz"))
checks <- list(check_columns(keys,paper,"full-width converted coordinates",keys=c("chrom","start","end")))
before <- fread(file.path(original,"territory_by_chrom.tsv"))
after <- fread(file.path(root,"territory_by_chrom.tsv"))
checks$earlier <- check_columns(after[,.(chrom,cls,ovl,bins=earlier)],before,"original grid",keys=c("chrom","cls","ovl"))
# Independent paper intervals, explicit one-based bin endpoints and the
# archived precedence checked against the new full vectors.
paper[label=="below_cutoff",label:="invariant"]
rows <- list()
for (chr in mouse_autosomes) {
    old <- readRDS(file.path(original,"labels",paste0(chr,".rds")))
    new <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
    ref <- integer(length(old$ovl))
    for (i in 3:1) {
        ranges <- paper[chrom==chr & label==overlay_names[i+1L]]
        for (j in seq_len(nrow(ranges))) {
            first <- ranges$start[j]%/%50L+1L
            last <- ceiling(ranges$end[j]/50L)
            ref[first:last] <- i
        }
    }
    stopifnot(identical(old$lab,new$lab),identical(old$ovl,new$historical),
           identical(old$rf,new$rf),identical(which(old$segment<0),which(new$segment<0)))
    rows[[chr]] <- data.table(chrom=chr,all=length(ref),unmatched=sum(ref!=new$ovl),
            assignments_changed=sum(ref!=old$ovl),readable_changed=sum(ref!=old$ovl & old$lab!=7L))
}
report <- rbindlist(rows)
write_precise(report,"verification/contacts/92o3_labels.tsv")
checks$changed <- check_columns(report[,.(chrom,changed=assignments_changed,unmatched)],
     fread(file.path(root,"shifted_bins.tsv.gz"))[,.(changed=.N,unmatched=0L),by=chrom],
     "separate conversion",keys="chrom")
d <- readRDS(file.path(root,"segments.rds"))
e <- readRDS(file.path(original,"segments.rds"))
collapse <- function(x) x[,.(n=sum(n_bins)),by=.(chrom,lab,acbit,element)]
checks$active <- check_columns(collapse(d),collapse(e),"unchanged element support",keys=c("chrom","lab","acbit","element"))
checks$segments <- check_columns(d[,.(n=sum(n_bins)),by=.(chrom,lab,ovl)],
                after[cls!="unreadable" & bins>0L,.(chrom,lab=match(cls,class_names)-1L,
                ovl=match(ovl,overlay_names)-1L,n=bins)],"corrected segment territory",keys=c("chrom","lab","ovl"))
write_comparisons(checks,"92o3.tsv")
