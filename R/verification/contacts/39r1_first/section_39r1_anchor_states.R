# 39_trans/section_39r1_anchor_states.R
# Which compartment and RING1B measurements describe each trans anchor?
# Unit  one 100 kb bin, its 25 kb PC1 rows and its overlapping peaks
# Inputs  31b HOMER rows, 25w4 plotted RING1B rows, control consensus BED,
#         39p1 anchor sets and 39p2 genome-wide map bin indices
# Outputs  39_trans/tables/{anchor_states.tsv.gz,pc1_rows.tsv.gz,
#          pc1_support.tsv,ring_means.tsv,ring_peak_hits.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39r1_anchor_states.R

source("39_trans/maps.R")
suppressPackageStartupMessages(library(GenomicRanges))
bins <- readRDS(file.path(out,"source_bins.rds"))
volcano <- fread("25_ring1b/tables/figure7/volcano.tsv.gz")
consensus_path <- file.path(paper_reference,"peaks/consensus/Epi/adult_ctrl_Ring1B.bed")
sites <- bins$adult_ctrl[,.(bin_id,chrom,bin,start,end,mid,autosome)]
for (name in names(bins)) {
    stopifnot(all(sites$chrom == bins[[name]]$chrom),all(sites$start==bins[[name]]$start),
              all(sites$end==bins[[name]]$end))
}
sites[, `:=`(adult_anchor=bins$adult_ctrl$anchor,P13_anchor=bins$P13_ctrl$anchor)]

# 39r1.1  Average the three replicates first, then the observed sub-bins ---
# The spatial review used available 25 kb starts from each age separately.
# The first HOMER column contains a command referring to PC1 tracks. Its
# text rows coerce to missing values, so only the three actual tracks count.
# Preserve the original group mean's compensated addition in file order.
aggregate_pc1 <- function(x) {
    ngr <- max(x$index)
    total <- compensation <- numeric(ngr)
    n <- integer(ngr)
    for (k in seq_len(max(x$order))) {
        selected <- which(x$order == k & is.finite(x$score))
        g <- x$index[selected]
        step <- x$score[selected]-compensation[g]
        t <- total[g]+step
        compensation[g] <- (t-total[g])-step
        total[g] <- t
        n[g] <- n[g]+1L
    }
    list(mean=total/n,n=n)
}
pc <- checks <- list()
for (stage in c("adult","P13")) {
    d <- readRDS(file.path("31_panels/tables",paste0(stage,"_compartments.rds")))
    d[, bin := start %/% 100000L]
    d[, index := sites[d,on=.(chrom,bin),which=TRUE]]
    d[, order := seq_len(.N),by=index]
    stopifnot(!anyNA(d$index),max(d$order)<=4L)
    for (group in c("ctrl","mut")) {
        id <- paste(stage,group,sep="_")
        fields <- paste0(group,"_M",1:3)
        x <- copy(d[,c("chrom","start","end","index","order",fields),with=FALSE])
        setnames(x,fields,c("M1","M2","M3"))
        x[, score := (M1+M2+M3)/3]
        stopifnot(all(x$score == d[[group]]))
        score <- aggregate_pc1(x)
        destination <- seq_along(score$mean)
        set(sites,i=destination,j=paste0(id,"_pc1"),value=score$mean)
        set(sites,i=destination,j=paste0(id,"_n"),value=score$n)
        pc[[id]] <- x[, .(chrom,start,end,bin_id=index-1L,order,M1,M2,M3,score)]
        checks[[id]] <- sites[autosome == TRUE,.N,by = .(positions = get(paste0(id,"_n")))]
    }
}
support <- rbindlist(checks,idcol = "sample")
print(support)
write_precise(support,file.path(out,"pc1_support.tsv"))
write_precise(rbindlist(pc,idcol="sample"),file.path(out,"pc1_rows.tsv.gz"))

# 39r1.2  Distinguish the control BED from the plotted differential peaks -
# The lab selected bins by a consensus BED overlap with midpoint ±50 kb.
# The color band instead averages printed fold changes from the three-
# pair workbook. There is no significance filter for that average.
consensus <- fread(consensus_path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
consensus <- consensus[chrom %in% autosomes]
candidate <- which(sites$autosome & (sites$adult_anchor | sites$P13_anchor))
regions <- GRanges(sites$chrom[candidate],IRanges(sites$mid[candidate]-50000L+1L,sites$mid[candidate]+50000L))
as_ranges <- function(chrom,start,end) GRanges(chrom,IRanges(start+1L,end))
control <- findOverlaps(regions,as_ranges(consensus$chrom,consensus$start,consensus$end))
sites[, ring_control := FALSE]
sites[candidate[unique(queryHits(control))],ring_control := TRUE]
print(sites[adult_anchor==TRUE,.N,by=.(autosome,ring_control)])

# 39r1.3  Keep any one-base changes in the differential color band --------
# The laboratory code compared the workbook's one-based Peak_Start to
# a BED right edge. A correct conversion subtracts one before comparison.
peaks <- volcano[plotted == TRUE & autosomal == TRUE]
hit_tables <- list()
for (policy in c("printed","bed")) {
    left <- if (policy == "printed") peaks$start else peaks$start-1L
    hits <- findOverlaps(regions,as_ranges(peaks$seqnames,left,peaks$end))
    matched <- peaks[subjectHits(hits),.(peak,start,end,Fold,printed_fold)]
    matched[, bin_id := sites$bin_id[candidate[queryHits(hits)]]]
    hit_tables[[policy]] <- matched
}
all_hits <- rbindlist(hit_tables,idcol="policy")
means <- all_hits[,.(n=.N,fold=mean(printed_fold),full_precision=mean(Fold)),by=.(policy,bin_id)]
for (version in c("printed","bed")) {
    selected <- means[policy==version]
    set(sites,j=paste0("ring_",version),value=selected$fold[match(sites$bin_id,selected$bin_id)])
}
changed <- sites[is.na(ring_printed)!=is.na(ring_bed) | abs(ring_printed-ring_bed)>0]
cat(nrow(changed),"bins change color estimates after conversion\n")
print(head(changed[,.(chrom,start,end,ring_printed,ring_bed)]))
write_precise(all_hits,file.path(out,"ring_peak_hits.tsv.gz"))
write_precise(means,file.path(out,"ring_means.tsv"))
write_precise(sites,file.path(out,"anchor_states.tsv.gz"))
cat("Saved 100 kb states and individual RING1B overlaps in",out,"\n")
