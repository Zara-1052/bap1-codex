# 39_trans/section_39t1_mark_ranks.R
# Do the 25 kb contact corners include the strongest chromatin sites?
# Unit  one 25 kb genomic bin with a signal rank and a resampling block
# Inputs  two merged maps per age and 31b4 profile values at autosomal bins
# Outputs  39_trans/tables/saddle/{bins.rds,corners.tsv,signal_sources.tsv,
#          assignments.tsv.gz,levels.tsv}
# Working directory  research/R. Rscript 39_trans/section_39t1_mark_ranks.R

source("39_trans/saddle_inputs.R")
q_low <- .025
q_high <- .975
bins_per_axis <- 40L
cutpoints <- q_low+(0:bins_per_axis)*((q_high-q_low)/bins_per_axis)
cutpoints[bins_per_axis+1L] <- q_high
corner_widths <- c(4L,8L)

# 39t1.1  Link both maps by position before comparing their marks --------
read_bins <- function(path) {
    file <- open_cooler(path)
    on.exit(file$close())
    b <- map_bins(file,25000L)
    w <- file[["bins/weight"]]
    stopifnot(!reticulate::py_to_r(w$attrs[["divisive_weights"]]))
    b[, valid := autosome & is.finite(weight)]
    b[, `:=`(artifact=excluded(b),extended=excluded(b,72000000L))]
    b[autosome==TRUE,segment := .GRP,by=.(chrom,start%/%20000000L)]
    b
}
records <- setNames(lapply(samples$map,read_bins),samples$id)
for (b in records) {
    stopifnot(all(b$chrom==records[[1L]]$chrom),all(b$start==records[[1L]]$start),
           all(b$end==records[[1L]]$end))
}
positions <- copy(records[[1L]][,.(bin_id,chrom,start,end,segment,autosome,artifact,extended)])
print(positions[, .N,by=.(autosome,artifact,extended)])
cat("Autosomal blocks of up to 20 Mb",max(positions$segment,na.rm=TRUE),"\n")

# 39t1.2  First recover the unmasked review, then the additional mask ----
# The earlier review ranked the blacklist-masked signals. A related lab
# script also removes the Atoh1-Cre and chromosome 8 intervals *after*
# computing the labels. Keep their influence on the same rank boundaries.
assignments <- boundaries <- counts <- sources <- list()
for (stage in c("adult","P13")) for (mark in marks) for (group in c("ctrl","mut")) {
    id <- paste(stage,mark,group,sep="_")
    path <- file.path(root,"blacklist_masked",stage,paste0("signal_",mark,"_",group,"_25kb.tsv"))
    # The unmodified cut points and label order can be reproduced from
    # the twelve native BigWigs. Keep the prior file path only for provenance.
    regenerated <- file.path("31_panels/tables/homer",paste0(id,".rds"))
    track <- readRDS(regenerated)
    idx <- positions[track,on=.(chrom,start,end),which=TRUE]
    stopifnot(!anyNA(idx),!anyDuplicated(idx),length(idx)==sum(positions$autosome))
    signal <- rep(NA_real_,nrow(positions))
    signal[idx] <- track$saddle_input
    edges <- quantile_cut(signal,(cutpoints*100)/100)
    labels <- findInterval(signal,edges)
    labels[!is.finite(signal)] <- -1L
    masked <- labels
    masked[positions$artifact] <- -1L
    membership <- data.table(stage,mark,group,bin_id=positions$bin_id,signal,label=labels,masked)
    assignments[[id]] <- membership
    boundaries[[id]] <- data.table(stage,mark,group,boundary=0:bins_per_axis,
                                   fraction=cutpoints,value=edges)
    sources[[id]] <- data.table(stage,mark,group,path,sha256=digest::digest(file=path,algo="sha256"),
                            regenerated,source_sha256=digest::digest(file=regenerated,algo="sha256"))
    for (width in corner_widths) {
        classes <- corner_status(labels,width)
        new <- corner_status(masked,width)
        counts[[length(counts)+1L]] <- data.table(timepoint=stage,mark,cond=group,corner=width,
              n_top=sum(classes==1L),n_bot=sum(classes==2L),n_nan=sum(labels<0L),
              edge_lo=edges[1L],edge_bot4=edges[width+1L],edge_top37=edges[41L-width],edge_hi=edges[41L],
              masked_top=sum(new==1L),masked_bottom=sum(new==2L),omitted_upper=sum(labels==41L))
    }
}
support <- rbindlist(counts)
print(support[corner==4L,.(timepoint,mark,cond,n_top,n_bot,masked_top,masked_bottom,omitted_upper)])
write_precise(rbindlist(sources),file.path(folder,"signal_sources.tsv"))
write_precise(rbindlist(assignments),file.path(folder,"assignments.tsv.gz"))
write_precise(rbindlist(boundaries),file.path(folder,"levels.tsv"))
write_precise(support,file.path(folder,"corners.tsv"))
saveRDS(list(maps=records,positions=positions,labels=lapply(assignments,"[[","label")),
        file.path(folder,"bins.rds"))
cat("Saved signal cut points and assignments in",folder,"\n")
