# 31_panels/section_31b5_partner_change.R
# Did a shift toward a more active compartment require a change of sign?
# Unit  one 25 kb position in the source differential table before the display mask
# Inputs  31b2 matched bins and tests, 31b3 weighted partner scores, 31b4 ChIP means
# Outputs  tables/homer/{age}_compartment_tests.tsv.gz, {top_positions,
#          top_after_transfer,partner_correlations,flagged_region,direction_counts}.tsv
# Working directory  research/R. Rscript 31_panels/section_31b5_partner_change.R

library(data.table)
source("shared/precision.R")
source("shared/decimal_input.R")
setDTthreads(1L)
out <- "31_panels/tables/homer"
marks <- c("K119ub","K27me3","K27ac")
ages <- c("P13","adult")
example_region <- c(105000000L,113000000L)
limit <- 12L

# 31b5.1  Contrast two contact profiles evaluated against the same partners
# A positive change means that the mutant contacts higher-control-PC1
# bins more than the control does. Use the same partner definition for
# both maps. A missing mutant signal leaves the trans contrast undefined.
join_affinity <- function(age) {
    tested <- readRDS(file.path(out,paste0(age,"_bin_tests.rds")))
    control <- readRDS(file.path(out,paste0(age,"_ctrl_affinity.rds")))
    mutant <- readRDS(file.path(out,paste0(age,"_mut_affinity.rds")))
    keys <- c("bin_id","chrom","start","end")
    for (k in keys) stopifnot(identical(tested[[k]],control[[k]]),identical(tested[[k]],mutant[[k]]))
    tested[,aff_ctrl := control$recorded]
    tested[,aff_mut := mutant$recorded]
    tested[,d_affinity := aff_mut-aff_ctrl]
    if (age=="adult") {
        bed <- readRDS(file.path(out,"width_bins.rds"))$bins
        k <- bed[tested,on=.(chrom,start),which=TRUE]
        tested[,change_bed := bed$change[k]]
        tested[,d_affinity_bed := mutant$bed_width-control$bed_width]
    }
    tested[valid==TRUE]
}
early <- join_affinity("P13")
print(early[1,.(chrom,start,pc1_ctrl,pc1_mut,dPC1,aff_ctrl,aff_mut,d_affinity)])

# 31b5.2  Match the same intervals to unmasked ChIP profiles before ratios
# Use the exact ratio without a pseudocount. A zero numerator or
# denominator produces an infinity. Zero in both yields undefined signal.
attach_marks <- function(d,age) {
    for (mark in marks) {
        ctrl <- readRDS(file.path(out,paste0(age,"_",mark,"_ctrl.rds")))
        mut <- readRDS(file.path(out,paste0(age,"_",mark,"_mut.rds")))
        key <- c("chrom","start","end")
        i <- ctrl[d,on=key,which=TRUE]
        j <- mut[d,on=key,which=TRUE]
        stopifnot(!anyNA(i),identical(i,j),length(i)==nrow(d))
        d[,(paste0("d",mark)) := log2(mut$trans_input[j]/ctrl$trans_input[i])]
    }
    d
}

# 31b5.3  Keep both meanings of direction
# The old dir field used A->B for every negative difference and B->A
# otherwise. In particular it assigned B->A to zero. Preserve that field
# and the actual sign transition separately from the direction of change.
top <- transfer <- correlations <- flagged <- directions <- list()
for (age in ages) {
    d <- if (age=="P13") early else join_affinity(age)
    d <- attach_marks(d,age)
    d[,dir := fifelse(dPC1<0,"A->B","B->A")]
    d[,transition := fcase(pc1_ctrl>0 & pc1_mut<0,"A->B",pc1_ctrl<0 & pc1_mut>0,"B->A",
                           pc1_ctrl==0 | pc1_mut==0,"zero boundary",default="same sign")]
    directions[[age]] <- d[,.(bins=.N,reported_flip=sum(flip),significant=sum(call)),
                          by=.(display,dir,direction,transition)]
    print(d[,.(n=.N,opposite_sign=sum(pc1_ctrl*pc1_mut<0),changed_pc1=sum(call),
                  change_without_switch=sum(call & !flip),unavailable=sum(!is.finite(d_affinity)))])
    d[,rank := frank(-abs(dPC1),ties.method="max")]
    selected <- d[call==TRUE][order(-abs(dPC1))]
    top[[age]] <- selected[seq_len(limit),.(chrom,start,end,dir,transition,dPC1,d_affinity,dK27me3,dK27ac,gene)]
    # The CSV with the old t tests was reopened to add the HOMER calls.
    # Two successive P13 entries then became an exact printed tie. Keep
    # the input order within ties and record both displays.
    after <- copy(d)
    after[,dPC1 := reparse_decimal(data.frame(value=dPC1))$value]
    transferred <- after[call==TRUE][order(-abs(dPC1))]
    transfer[[age]] <- transferred[seq_len(limit),.(chrom,start,end,dir,transition,dPC1,d_affinity,dK27me3,dK27ac,gene)]
    region <- d[chrom=="chr10" & start>=example_region[1] & start<example_region[2]]
    flagged[[age]] <- region[,.(n=.N,original_first=dir[1],mean_delta=mean(dPC1),
                     mean_affinity=mean(d_affinity,na.rm=TRUE),max_abs=max(abs(dPC1)),
                     rank=min(rank),family=nrow(d))]
    score <- function(x,y,definition) {
        valid <- is.finite(x) & is.finite(y)
        data.table(definition,n=sum(valid),missing=sum(!valid),pearson=cor(x[valid],y[valid]))
    }
    association <- score(d$dPC1,d$d_affinity,"HOMER")
    if (age=="adult") association <- rbind(association,score(d$change_bed,d$d_affinity_bed,"BED width"))
    correlations[[age]] <- association
    print(association)
    write_precise(d,file.path(out,paste0(age,"_compartment_tests.tsv.gz")))
}
write_precise(rbindlist(top,idcol="age"),file.path(out,"top_positions.tsv"))
write_precise(rbindlist(transfer,idcol="age"),file.path(out,"top_after_transfer.tsv"))
write_precise(rbindlist(correlations,idcol="age"),file.path(out,"partner_correlations.tsv"))
write_precise(rbindlist(flagged,idcol="age"),file.path(out,"flagged_region.tsv"))
write_precise(rbindlist(directions,idcol="age"),file.path(out,"direction_counts.tsv"))
cat("Saved the complete 25 kb comparisons and both meanings of direction in",out,"\n")
