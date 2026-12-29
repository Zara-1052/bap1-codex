# 92_provenance/section_92m2_subset_rules.R
# Would a smaller library set explain the ATAC and H2AK119ub consensus coordinates?
# Unit  candidate library subset and every consensus peak, chromosomes 1–19 and X
# Inputs  92m1 support partitions and the 92l2 peak registry
# Outputs  92_provenance/tables/consensus/{subsets,top_subsets,atac_*}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92m2_subset_rules.R
# Exploratory. The same target intervals rank and evaluate the rules.

source("92_provenance/consensus.R")
out <- "92_provenance/tables/consensus"
files <- fread(file.path(out,"registry.tsv"))
mask <- fread("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",header=FALSE,
              col.names=c("chrom","start","end","region"))
folder <- file.path(out,"partitions")
minimum_width <- 200L

# 92m2.1  Require one, two or three supporting controls at every base -------
# Test every subset of at least two adult controls. A second filename
# search in the original study could add late controls. Check that this
# search and the previous one agree before reusing the support partition.
rank_sets <- function(assay) {
    record <- readRDS(file.path(folder,paste0(assay,".rds")))
    part <- record$part
    target <- record$target
    all <- files[(mark==assay & use & genotype=="ctrl") |
                (assay=="K119ub" & subset_extra),file]
    stopifnot(identical(all,colnames(part$covered)))
    grid <- list()
    for (size in 2:length(all)) {
        for (members in combn(all,size,simplify=FALSE)) {
            support <- rowSums(part$covered[,members,drop=FALSE])
            for (k in seq_len(min(size,3L))) {
                keep <- support>=k
                if (!any(keep)) next
                n_regions <- sum(keep & !c(FALSE,head(keep,-1L)))
                grid[[length(grid)+1L]] <- data.table(mark=assay,k=k,n_libs=size,
                     libs=paste(members,collapse=";"),n_intervals=n_regions,n_consensus=nrow(target),
                     bp_jaccard=base_jaccard(part,keep))
            }
        }
    }
    ranked <- rbindlist(grid)
    setorder(ranked,-bp_jaccard,-k,-libs,-n_intervals)
    ranked[,rank:=.I]
    # Rebuild all five winners for the endpoint test. High Jaccard need
    # not imply that most individual interval boundaries are recovered.
    top <- copy(head(ranked,5L))
    for (i in seq_len(nrow(top))) {
        members <- strsplit(top$libs[i],";",fixed=TRUE)[[1]]
        chosen <- rowSums(part$covered[,members,drop=FALSE])>=top$k[i]
        calls <- merge_pieces(part,chosen)
        stopifnot(nrow(calls)==top$n_intervals[i])
        top[i,consensus_matched_pm1:=sum(matches_within_one(target,calls))]
        top[i,same_bases:=sum(matches_within_one(target,calls,0L))]
    }
    list(grid=ranked,top=top)
}
ub <- rank_sets("K119ub")
print(ub$top[1])
atac <- rank_sets("ATAC")
print(atac$top[,.(rank,k,n_libs,n_intervals,bp_jaccard,consensus_matched_pm1)])
write_precise(rbind(ub$grid,atac$grid),file.path(out,"subsets.tsv"))
write_precise(rbind(ub$top,atac$top),file.path(out,"top_subsets.tsv"))

# 92m2.2  Which ATAC intervals were left out? -----------------------------
# The five-control rule can cover every target and still produce extra
# intervals. Keep the two March and three July libraries identifiable.
a <- readRDS(file.path(folder,"ATAC.rds"))
candidates <- merge_pieces(a$part,rowSums(a$part$covered)>=2L)
candidates[,in_consensus:=overlap_calls(candidates,a$target)]
candidates[,width:=end-start]
members <- colnames(a$part$covered)
stopifnot(identical(substr(members,1L,6L),c(rep("250310",2L),rep("250731",3L))))
for (i in seq_along(members)) {
    intervals <- bed_calls(files[file==members[i],path])
    candidates[,(paste0("lib",i-1L)):=overlap_calls(candidates,intervals)]
}
candidates[,`:=`(n_batch1=lib0+lib1,n_batch2=lib2+lib3+lib4)]
batches <- candidates[,.N,by=.(n_batch1,n_batch2,in_consensus)]
chromosomes <- candidates[,.N,by=.(chrom,in_consensus)]
widths <- candidates[,.(n=.N,mean=mean(width),sd=sd(width),minimum=min(width),
                 q25=quantile(width,.25),median=as.numeric(median(width)),q75=quantile(width,.75),
                 maximum=max(width)),by=in_consensus]
print(widths)
print(dcast(batches,n_batch1+n_batch2~in_consensus,value.var="N"))

# 92m2.3  Test the subsequent width-plus-mask explanation ------------------
# This cutoff was suggested by the observed shortest included interval.
# Keep the disagreement even if only a single interval remains.
candidates[,cre_overlap:=overlap_calls(candidates,mask)]
candidates[,predicted:=width>=minimum_width & !cre_overlap]
unexplained <- candidates[predicted!=in_consensus]
print(candidates[in_consensus==FALSE & width>=minimum_width,.(long_absent=.N,overlap=sum(cre_overlap))])
print(unexplained)
write_precise(candidates,file.path(out,"atac_gap.tsv.gz"))
write_precise(unexplained,file.path(out,"atac_unexplained.tsv"))
write_precise(widths,file.path(out,"atac_widths.tsv"))
write_precise(chromosomes,file.path(out,"atac_chromosomes.tsv"))
write_precise(batches,file.path(out,"atac_batches.tsv"))
cat("Saved",nrow(ub$grid)+nrow(atac$grid),"subset and cutoff comparisons in",out,"\n")
