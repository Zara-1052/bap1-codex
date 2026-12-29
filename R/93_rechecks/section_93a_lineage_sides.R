# 93_rechecks/section_93a_lineage_sides.R
# Is the side with the larger H2AK119ub shift already different in controls?
# Unit  two arms of one atlas center, with three libraries per genotype
#       in each split and one female and one male DNA pool per batch
# Inputs  split map from 21a and BAP1_ARM_DIR from 21b
# Outputs  93_rechecks/tables/{lineage_*,oriented_*}
# Working directory  research/R. Rscript 93_rechecks/section_93a_lineage_sides.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("21_variant/arm_measurements.R")
source("21_variant/grid_models.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "93_rechecks/tables"
splits <- fread("21_variant/tables/splits.tsv")
ub <- splits[mark=="ub"]
batches <- list(b1=c("F","M"),b2=c("F-B2","M-B2"))
dir.create(out,showWarnings=FALSE,recursive=TRUE)
print(ub)
stopifnot(!anyDuplicated(ub$track),all(ub[, .N,by=.(condition,split)]$N==3))

# 93a.1  Pair both sides before requiring sequence support ------------------
# Distance bands are inherited from 21b. At 2–5 kb, for example, the
# arm comprises bases 2,001 through 5,000 inclusive relative to center.
dna_names <- unlist(lapply(c("ctrl","mut"),function(g) unlist(lapply(unlist(batches),function(s)
    paste0("evoC-Bap1-",g,"-",s,"_",c("mc","hmc"))))),use.names=FALSE)
fields <- c("reference","center","id","band","side","ncg","ns",ub$track,dna_names)
read_arms <- function(chr) {
    path <- file.path(arm_dir,paste0(chr,".parquet"))
    arms <- as.data.table(read_parquet(path,fields))[reference=="lineage"]
    arms[,chrom:=chr]
    arms
}
arms <- rbindlist(lapply(paste0("chr",1:19),read_arms))
left <- arms[side=="L"]
right <- arms[side=="R"]
keys <- c("chrom","id","band")
stopifnot(!anyDuplicated(left,by=keys),!anyDuplicated(right,by=keys))
pairs <- merge(left[,.(chrom,id,band,center,nL=ncg,nsL=ns,i=.I)],
               right[,.(chrom,id,band,center,nR=ncg,nsR=ns,j=.I)],
               by=c(keys,"center"),sort=FALSE,all=TRUE)
pairs[,eligible:=!is.na(i) & !is.na(j) & nL>=3 & nR>=3 & nsL==0 & nsR==0]
print(pairs[, .N,by=.(band,eligible)])
write_precise(pairs[eligible==FALSE],file.path(out,"lineage_omissions.tsv.gz"))
used <- pairs[eligible==TRUE]
print(used[band==3L][1:3])

# 93a.2  Subtract log genotype effects between the arms --------------------
# The audit computed these means directly from the float32 signal columns.
# Preserve that precision in additions and the log2, with no truncation
# of small negative signals. The study in 21d used a double-precision mean.
logged <- function(arm,ids,set,group) {
    selected <- ub[split==set & condition==group,track]
    a <- arm[[selected[1]]][ids]
    b <- arm[[selected[2]]][ids]
    c <- arm[[selected[3]]][ids]
    mean_signal <- single_precision(single_precision(single_precision(a+b)+c)/3)
    single_log2(mean_signal+.25)
}
change <- function(arm,ids,set) single_precision(logged(arm,ids,set,"mut")-logged(arm,ids,set,"ctrl"))
used[,A:=single_precision(change(right,j,"A")-change(left,i,"A"))]
used[,B:=single_precision(change(right,j,"B")-change(left,i,"B"))]
agreement <- used[,.(eligible=.N,r_AB=cor(A,B)),by=band]
print(agreement)

# 93a.3  Choose a fixed number from split A only ---------------------------
# Compare the audit's nearest integer to the study's inclusive 80th
# percentile, holding the signal calculation fixed. Flag cutoff ties.
used[,rank:=frank(-abs(A),ties.method="first"),by=band]
used[,selected:=rank<=round(.2*.N),by=band]
used[,percentile:=abs(A)>=quantile(abs(A),.8,names=FALSE) & abs(A)>0,by=band]
used[,direction:=sign(A)]
thresholds <- used[,{
    edge <- min(abs(A[selected]))
    list(audit=sum(selected),inclusive=sum(percentile),changed=sum(selected!=percentile),
         threshold=edge,at_threshold=sum(abs(A)==edge),selected_at_threshold=sum(abs(A)==edge & selected))
},by=band]
print(thresholds)
write_precise(agreement,file.path(out,"lineage_agreement.tsv"))
write_precise(thresholds,file.path(out,"lineage_cutoffs.tsv"))
write_precise(used,file.path(out,"lineage_membership.tsv.gz"))

# 93a.4  Read out the two DNA batches separately ---------------------------
# Subtract mutant minus control within sex, then average the sexes.
# Orient by split A toward the arm with greater change, preserving both
# the control imbalance and change in percentage points.
arm_dna <- function(arm,rows,sexes,form,baseline=FALSE) {
    by_sex <- lapply(sexes,function(s) {
        control <- arm[[paste0("evoC-Bap1-ctrl-",s,"_",form)]][rows]
        mutant <- arm[[paste0("evoC-Bap1-mut-",s,"_",form)]][rows]
        if (baseline) control else single_precision(mutant-control)
    })
    single_precision((by_sex[[1]]+by_sex[[2]])/2)
}
oriented <- function(chosen,batch) {
    physical <- batches[[batch]]
    contrast <- function(form,control=FALSE) {
        r <- arm_dna(right,chosen$j,physical,form,control)
        l <- arm_dna(left,chosen$i,physical,form,control)
        single_precision(r-l)*chosen$direction
    }
    selected <- chosen[,.(chrom,id,band,center,direction)]
    selected[,`:=`(batch=batch,oriented_mc=contrast("mc"),ctrl_imbalance_mc=contrast("mc",TRUE),
            oriented_hmc=contrast("hmc"),ctrl_imbalance_hmc=contrast("hmc",TRUE))]
    selected
}
example <- oriented(used[band==3 & selected==TRUE],"b1")
print(head(example))
points <- rbindlist(lapply(names(batches),function(batch) oriented(used[selected==TRUE],batch)))
estimates <- points[,.(selected=.N,oriented_mc=mean(oriented_mc),oriented_hmc=mean(oriented_hmc),
                ctrl_imbalance_mc=mean(ctrl_imbalance_mc),ctrl_imbalance_hmc=mean(ctrl_imbalance_hmc)),by=.(band,batch)]
estimates[,`:=`(oriented_sum=oriented_mc+oriented_hmc,ctrl_imbalance_sum=ctrl_imbalance_mc+ctrl_imbalance_hmc)]
print(estimates[band>=3])
write_precise(points,file.path(out,"oriented_positions.tsv.gz"))
write_precise(estimates,file.path(out,"oriented_estimates.tsv"))
cat("Saved unbalanced comparisons and cutoff decisions in",out,"\n")
