# 31_panels/section_31a5_pc1_width.R
# Would the reported adult calls change if each PC1 mean used its BED width?
# Unit  one adult 25 kb bin, with six measurements and the testing family intact
# Inputs  31a2 original and width-adjusted fits, 31b masks and 33a shared annotations
# Outputs  tables/homer/width_{records,impact,switches,targets}.tsv[.gz] and width_bins.rds
# Working directory  research/R. Rscript 31_panels/section_31a5_pc1_width.R
# Sensitivity after 33a. The early assay is held fixed in both comparisons.

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "31_panels/tables/homer"
fixed <- readRDS(file.path(out,"paper_adult_PC1.rds"))
bed <- readRDS(file.path(out,"bed_adult_PC1.rds"))
registered <- readRDS("31_panels/tables/adult_compartments.rds")
regions <- readRDS("31_panels/tables/panel_regions.rds")
joint <- readRDS("33_compartments/tables/pc1_bins.rds")
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
threshold <- .2
states <- c("A_cmpt","B_cmpt","PC1_up","PC1_down")

# 31a5.1  Compare the models before restricting to displayed positions
# Both models use the six original genomic tracks. Each value was first
# rounded to three places, so a common scale factor can act unequally.
stopifnot(identical(fixed$id,bed$id))
difference <- as.matrix(bed[,..samples])-as.matrix(fixed[,..samples])
diagnostic <- fixed[,.(id,chrom,start,end,autosome,shift_fixed=shift,q_fixed=q,call_fixed=call)]
diagnostic[,changes := rowSums(difference!=0)]
diagnostic[,shift_bed := bed$shift]
diagnostic[,q_bed := bed$q]
diagnostic[,call_bed := bed$call]
diagnostic[,decision := fcase(call_fixed & !call_bed,"lost",!call_fixed & call_bed,"added",default="unchanged")]
impact <- diagnostic[,.(rows=.N,measurements=sum(changes),changed_bins=sum(changes>0L),
                             effect_changed=sum(shift_fixed!=shift_bed),max_abs_q=max(abs(q_bed-q_fixed))),
                     by=.(autosome,decision)]
print(impact)
print(diagnostic[decision=="added" & autosome][1])
write_precise(diagnostic,file.path(out,"width_records.tsv.gz"))
write_precise(impact,file.path(out,"width_impact.tsv"))

# 31a5.2  Compute the revised adult group means with the original sum order
# Keep the masks and all target definitions in 31b fixed, including
# the distinction between a change and a compartment reversal.
revised <- bed[autosome==TRUE]
revised[,ctrl := (ctrl_M1+ctrl_M2+ctrl_M3)/3]
revised[,mut := (mut_M1+mut_M2+mut_M3)/3]
revised[,change := mut-ctrl]
revised[,A_cmpt := ctrl>0]
revised[,B_cmpt := ctrl<0]
revised[,PC1_up := difference_print>0 & q_print<.05]
revised[,PC1_down := difference_print<0 & q_print<.05]
revised[,clean := !hits(revised,regions$mask)]
stopifnot(all(revised$chrom==registered$chrom),all(revised$start==registered$start),
          identical(revised$clean,registered$clean))
new <- list(old=list(),by_bin=list(),measured=regions$targets$adult$measured)
summary <- list()
for (name in states) {
    active <- revised[[name]]
    new$by_bin[[name]] <- revised[active & clean,..bed_key]
    new$old[[name]] <- unmasked(merge_bed(revised[active]),regions$mask)
    prior <- regions$targets$adult
    for (stage in c("old","by_bin")) {
        previous <- hits(registered,prior[[stage]][[name]])
        updated <- hits(registered,new[[stage]][[name]])
        summary[[paste(stage,name)]] <- data.table(stage,name,n_before=sum(previous),n_after=sum(updated),
                            removed=sum(previous & !updated),added=sum(!previous & updated))
    }
}
print(rbindlist(summary))
write_precise(rbindlist(summary),file.path(out,"width_targets.tsv"))
saveRDS(list(bins=revised,targets=new),file.path(out,"width_bins.rds"))

# 31a5.3  Inspect changed signs and thresholds under 33a's mark definitions
# Hold P13, the marks and the set of jointly observed bins fixed. Compare
# the count with adult mutant PC1 above zero to the count with shift >0.2.
ids <- revised[joint,on=bed_key,which=TRUE]
stopifnot(length(ids)==nrow(joint),!anyNA(ids))
shift <- joint[,.(chrom,start,end,both_old,both,clean,flip,held,in_A,P13_ctrl,
                   adult_ctrl,adult_mut,adult_change)]
shift[,control_bed := revised$ctrl[ids]]
shift[,mutant_bed := revised$mut[ids]]
shift[,flip_bed := P13_ctrl>0 & control_bed<0]
shift[,held_bed := mutant_bed-control_bed>threshold]
shift[,in_A_bed := mutant_bed>0]
print(shift[,.(shared=.N,flip_change=sum(flip!=flip_bed),
             shifted_change=sum(held!=held_bed),positive_change=sum(in_A!=in_A_bed))])
print(shift[both_old==TRUE,.(before=sum(flip),after=sum(flip_bed),above_zero_before=sum(flip & in_A),
               above_zero_after=sum(flip_bed & in_A_bed),shift_before=sum(flip & held),
               shift_after=sum(flip_bed & held_bed))])
write_precise(shift,file.path(out,"width_switches.tsv.gz"))
cat("Saved altered adult PC1 membership and the fixed-P13 comparison in",out,"\n")
