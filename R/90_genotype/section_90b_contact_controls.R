# 90_genotype/section_90b_contact_controls.R
# Could a batch mistake or the definition of a contact explain the depletion?
# Unit  observed contact ends per Hi-C map, before ICE normalization
# Inputs  90a map registry, 12 Juicer replicates, four merged maps
# Outputs  90_genotype/tables/{batch_link,hic_check,cre_marker_hic,contact_*}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90b_contact_controls.R

source("90_genotype/juicer.R")
source("shared/precision.R")
out <- "90_genotype/tables"
labs <- fread(file.path(out,"hic_libraries.tsv"))
merged_dir <- "/data2/codex/repos/hic"
batches <- data.table(stage=c("adult","P13"),series=c("250402","250831"))
start <- 31243000L
stop_bp <- start+25000L
core <- 12:13
flanks <- c(1:10,16:25)
atoh1 <- c(64725000L,64735000L)
insertion <- c(49660000L,49835000L)
pad <- 1000000L
chromosomes <- paste0("chr",1:19)

# 90b.1  Do two distinct totals identify the same replicate groups? ----------
# The 25 kb region includes all 25 bins, including the two gaps.
totals <- function(path) {
    h <- straw$HiCFile(path)
    size <- chrom_sizes(h)["chr14"]
    local <- outside_ends(observed(h,"chr14"),size,start)
    chromosome <- pixels(observed(h,"chr14",width=1000000L),0,size,0,size)
    list(bap1_block_ends=sum(local),chr14_1Mb_total=sum(chromosome$n,na.rm=TRUE))
}
replicates <- labs[,totals(path),by=.(stage,library,path)]
replicates[,genotype:=sub("_M.*","",library)]
pooled <- replicates[,.(bap1_block_ends=sum(bap1_block_ends),chr14_1Mb_total=sum(chr14_1Mb_total)),
                     by=.(stage,genotype)]
pooled[,source:=paste0(stage,"_reps_sum")]
merges <- batches[,.(genotype=c("ctrl","mut")),by=.(stage,series)]
merges[,path:=file.path(merged_dir,series,paste0(genotype,"_merged.hic"))]
merged <- merges[,totals(path),by=.(stage,series,genotype,path)]
merged[,source:=paste0("merged_",series)]
key <- c("stage","genotype","bap1_block_ends","chr14_1Mb_total")
if (!fsetequal(pooled[,..key],merged[,..key])) {print(pooled);print(merged);stop("Batch discrepancy")}
links <- rbind(pooled,merged[,!c("series","path")],use.names=TRUE)
print(links)
write_precise(links,file.path(out,"batch_link.tsv"))
write_precise(rbind(replicates,merged,fill=TRUE),file.path(out,"contact_files.tsv"))

# 90b.2  Can we see the deletion with different partners? --------------------
# The second definition drops the partially intronic third bin, then
# counts distant cis and interchromosomal contacts separately.
end_profiles <- function(h) {
    sizes <- chrom_sizes(h)
    region <- pixels(observed(h,"chr14"),start,stop_bp,0,sizes["chr14"])
    cis <- contact_ends(region)[a>=start & a<stop_bp]
    distant <- bin_totals(cis[abs(a-b)>=50000L],start,stop_bp)
    # Literal 25 kb to 10 Mb distances in the overview give a sensitivity
    # to the original block-edge criterion in 90a.
    pair_distance <- bin_totals(cis[abs(a-b)>=25000L & abs(a-b)<=1e7],start,stop_bp)
    trans <- lapply(setdiff(chromosomes,"chr14"),function(other) {
        if (as.integer(sub("chr","",other))>14L) {
            raw <- pixels(observed(h,"chr14",other),start,stop_bp,0,sizes[other])
            raw[,a:=x]
        } else {
            raw <- pixels(observed(h,other,"chr14"),0,sizes[other],start,stop_bp)
            raw[,a:=y]
        }
        bin_totals(raw[is.finite(n)],start,stop_bp)
    })
    data.table(bin=1:25,bin_start=start+(0:24)*1000L,
               distant,pair_distance,trans=Reduce("+",trans))
}
profiles <- labs[,end_profiles(straw$HiCFile(path)),by=.(stage,library,condition)]
print(profiles[stage=="adult" & library=="mut_M1" & bin %between% c(11,15)])
depth <- profiles[,.(cis_core=sum(distant[bin %in% core]),cis_flank=sum(distant[bin %in% flanks]),
                      trans_core=sum(trans[bin %in% core]),trans_flank=sum(trans[bin %in% flanks]),
                      literal_core=sum(pair_distance[bin %in% 12:14]),
                      literal_flank=sum(pair_distance[bin %in% flanks])),
                  by=.(stage,library,condition)]
# Use the ratio of sums across controls after excluding the focal library.
retained <- function(c,f,ctrl) (c/f)/((sum(c[ctrl])-c*ctrl)/(sum(f[ctrl])-f*ctrl))
depth[,cis_retention:=retained(cis_core,cis_flank,condition=="control"),by=stage]
depth[,trans_retention:=retained(trans_core,trans_flank,condition=="control"),by=stage]
depth[,literal_retention:=retained(literal_core,literal_flank,condition=="control"),by=stage]
write_precise(profiles,file.path(out,"contact_distance.tsv"))

# 90b.3  Is the putative insertion at a second locus visible directly? -------
# The local ratio compares 10 Atoh1 bins with 2,000 neighboring bins.
# A separation of at least 20 kb is required for this local ratio.
cre_marker <- function(h) {
    lo <- atoh1[1]-pad
    hi <- atoh1[2]+pad
    cis <- pixels(observed(h,"chr6"),lo,hi,lo-1e7,hi+1e7)
    valid <- contact_ends(cis)[a>=lo & a<hi & abs(a-b)>=20000L]
    coverage <- bin_totals(valid,lo,hi)
    pos <- seq(lo,hi-1000L,by=1000L)
    inside <- pos>=atoh1[1] & pos<atoh1[2]
    marker <- mean(coverage[inside])
    background <- mean(coverage[!inside])

    # Use raw 5 kb trans counts. The original off-target control on chr6
    # was 40 kb wide. An exact 2 Mb translation of the 30 kb test is
    # 10 kb shorter. Save both counts plus a distinct chr8 displacement.
    z <- observed(h,"chr6","chr8",width=5000L)
    x <- atoh1+c(-10000L,10000L)
    y <- insertion+c(-100000L,100000L)
    count <- function(a,b) sum(pixels(z,a[1],a[2],b[1],b[2])$n,na.rm=TRUE)
    list(atoh1_ends_per_kb=marker,bg_ends_per_kb=background,atoh1_ratio=marker/background,
         trans_atoh1_x_chr8ins=count(x,y),trans_ctrlwindow_x_chr8ins=count(x-2e6+c(0,1e4),y),
         same_width_ctrl=count(x-2e6,y),atoh1_x_chr8_offtarget=count(x,y+5e6))
}
markers <- labs[,cre_marker(straw$HiCFile(path)),by=.(stage,library,label=condition)]
markers[,assay:="HiC"]
checks <- merge(depth,markers[,.(stage,library,atoh1_x_chr8ins=trans_atoh1_x_chr8ins,
                                atoh1_x_chr8_offtarget)],by=c("stage","library"),all=TRUE)
stopifnot(nrow(checks)==nrow(labs),!anyNA(checks))
print(checks[,.(stage,library,cis_retention,trans_retention,literal_retention,atoh1_x_chr8ins)])
print(markers[,.(stage,library,atoh1_ratio,trans_ctrlwindow_x_chr8ins,same_width_ctrl)])
write_precise(markers,file.path(out,"cre_marker_hic.tsv"))
write_precise(checks,file.path(out,"hic_check.tsv"))
cat("Saved batch, distance and insertion checks in",out,"\n")
