# 31_panels/section_31b2_compartment_tests.R
# What changes when a PC1 shift is tested using the old t test instead of HOMER's moderated test?
# Unit  one 25 kb bin in the age-specific merged control Cooler
# Inputs  31a2 PC1 fits, 39t1 independently decoded 25 kb weights, 250123 blacklist
# Outputs  tables/homer/{adult,P13}_bin_tests.rds, test_masks.tsv, pc1_methods.tsv
# Working directory  research/R. Rscript 31_panels/section_31b2_compartment_tests.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "31_panels/tables/homer"
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
maps <- readRDS("39_trans/tables/saddle/bins.rds")$maps
blacklist <- read_autosomes(file.path(lab,"hic/cool/paper/reference/masks/250123blacklist.bed"))
control <- paste0("ctrl_M",1:3)
mutant <- paste0("mut_M",1:3)
min_start <- 3000000L
q_cutoff <- .05
ages <- c("P13","adult")

# 31b2.1  Hold the reference at the control genotype
# Restrict to control visibility, both finite PC1 means and positions
# away from the first 3 Mb and the three line-specific artifact regions.
# Do not exclude the 250123 blacklist until the plotting stage.
place_scores <- function(age) {
    model <- readRDS(file.path(out,paste0("paper_",age,"_PC1.rds")))
    table <- maps[[paste0(age,"_ctrl")]]
    rows <- model[table,on=.(chrom,start),which=TRUE]
    stopifnot(length(rows)==nrow(table),!anyDuplicated(rows[!is.na(rows)]))
    linked <- model[rows]
    d <- cbind(table[,.(bin_id,chrom,start,end,weight,autosome,artifact)],
               linked[,.(gene,ctrl_M1,ctrl_M2,ctrl_M3,mut_M1,mut_M2,mut_M3,p=p_print,padj=q_print)])
    d[,pc1_ctrl := (ctrl_M1+ctrl_M2+ctrl_M3)/3]
    d[,pc1_mut := (mut_M1+mut_M2+mut_M3)/3]
    d[,dPC1 := pc1_mut-pc1_ctrl]
    d[,reason := fcase(!autosome,"nonautosome",start<min_start,"centromere",
                        !is.finite(weight),"control weight",!is.finite(dPC1),"PC1 missing",
                        artifact,"line artifact",default="tested")]
    d[,valid := reason=="tested"]
    d[,display := FALSE]
    eligible <- which(d$valid)
    d[eligible,display := !hits(d[eligible],blacklist)]
    d
}
early <- place_scores("P13")
print(early[, .N,by=.(reason,display)])
print(early[valid==TRUE][1])

# 31b2.2  Reconstruct the original equal-variance t test
# The earlier adjustment used only finite tests in the selected bins.
# By contrast, 31a2 fits the complete HOMER input including chrX.
# A positive shift is toward A. Changing sign is a separate condition.
student <- function(d) {
    selected <- d[valid==TRUE]
    control_var <- rowSums((as.matrix(selected[,..control])-selected$pc1_ctrl)^2)/2
    mutant_var <- rowSums((as.matrix(selected[,..mutant])-selected$pc1_mut)^2)/2
    pooled <- (control_var+mutant_var)/2
    statistic <- selected$dPC1/sqrt(pooled*(1/3+1/3))
    p <- 2*pt(abs(statistic),df=4,lower.tail=FALSE)
    adjusted <- rep(NA_real_,length(p))
    finite <- is.finite(p)
    adjusted[finite] <- p.adjust(p[finite],"BH")
    data.table(p_ttest=p,padj_ttest=adjusted)
}
masks <- comparisons <- list()
for (age in ages) {
    d <- if (age=="P13") early else place_scores(age)
    old <- student(d)
    d[valid==TRUE,c("p_ttest","padj_ttest") := old]
    d[,call := valid & padj<q_cutoff]
    d[,earlier_call := valid & is.finite(padj_ttest) & padj_ttest<q_cutoff]
    d[,flip := valid & sign(pc1_ctrl)!=sign(pc1_mut)]
    d[,direction := fcase(!valid,NA_character_,dPC1>0,"toward A",dPC1<0,"toward B",default="tie")]
    masks[[age]] <- d[,.(n=.N),by=.(reason,display)]
    comparisons[[age]] <- d[valid==TRUE,.(bins=.N,switches=sum(flip),
            earlier=sum(earlier_call),moderated=sum(call),both=sum(earlier_call & call),
            earlier_only=sum(earlier_call & !call),moderated_only=sum(call & !earlier_call)),
            by=.(display,direction)]
    print(comparisons[[age]][display==TRUE])
    saveRDS(d,file.path(out,paste0(age,"_bin_tests.rds")))
}
write_precise(rbindlist(masks,idcol="age"),file.path(out,"test_masks.tsv"))
write_precise(rbindlist(comparisons,idcol="age"),file.path(out,"pc1_methods.tsv"))
cat("Saved the complete control-map supports and both tests in",out,"\n")
