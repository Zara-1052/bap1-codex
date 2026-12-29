# 90_genotype/section_90g_pool_comparison.R
# Why is the female batch-2 mutant pool less depleted in evoC than in EM?
# Unit  one adult CpG and one pair of pools sharing the same three mice
# Inputs  90c site depths, 90d features, 90f estimates, 01 and 02 pool keys
# Outputs  90_genotype/tables/{core_*,matched_pools,mouse_3193,marker_limits}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90g_pool_comparison.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "90_genotype/tables"
cohort <- "01_measurements/tables/deep_EM_evoC.tsv"
tracks <- "02_chromatin_signals/tables/k36_to_pools.tsv"
sites <- fread(file.path(out,"evoc_sites.tsv.gz"))[stage=="adult" & locus=="Bap1"]
rates <- fread(file.path(out,"retention.tsv"))
features <- fread(file.path(out,"em_bap1_features.tsv"))
focus <- "evoC-Bap1-mut-F-B2"

# 90g.1  Can a single CpG account for the gap? -----------------------------
# A CpG absent in the test pool contributes zero depth. It remains in the
# count when covered in controls. Recalculate the reference after omission.
reference <- sites[condition=="control",.(ctrl=sum(num_total)),by=.(window,pos)]
by_cpg <- function(id) {
    sample <- sites[library==id,.(window,pos,own=num_total)]
    joint <- merge(reference,sample,by=c("window","pos"),all=TRUE)
    joint[is.na(own),own:=0L]
    joint[is.na(ctrl),ctrl:=0L]
    baseline <- joint[window=="flank",sum(own)/sum(ctrl)]
    core <- joint[window=="core"]
    core[,`:=`(library=id,flank_ratio=baseline,relative=(own/ctrl)/baseline,
              leave_out=((sum(own)-own)/(sum(ctrl)-ctrl))/baseline)]
    core
}
one <- by_cpg(focus)
print(one[order(relative)][1:5])
diagnostic <- rbindlist(lapply(unique(sites[condition=="mutant",library]),by_cpg))
overview <- diagnostic[,.(positions=.N,observed=sum(own>0),median=median(relative),mean=mean(relative),
                      leave_min=min(leave_out),leave_max=max(leave_out),
                      full=(sum(own)/sum(ctrl))/flank_ratio[1]),by=library]
print(overview)
write_precise(diagnostic,file.path(out,"core_positions.tsv"))
write_precise(overview,file.path(out,"core_robustness.tsv"))

# 90g.2  Compare only the part measured in both DNA assays -----------------
# The last complete EM interval ends before the 3' part of the evoC core.
# Keep the evoC flank fixed to isolate core membership from normalization.
last <- features[part=="core",max(end)]
sites[,region:=fcase(window=="flank","flank",pos<=last,"core_EMspan",default="core_3prime")]
print(sites[condition=="control",.(distinct_positions=uniqueN(pos)),by=region])
totals <- sites[,.(calls=sum(num_total)),by=.(library,label=condition,region)]
parts <- dcast(totals,library+label~region,value.var="calls",fill=0)
parts[,ctrl:=label=="control"]
for (name in c("core_EMspan","core_3prime")) {
    x <- parts[[name]]
    ref <- sum(x[parts$ctrl])-parts$ctrl*x
    parts[, (paste0(name,"_n")):=x]
    parts[, (name):=(x/flank)/(ref/(sum(flank[ctrl])-ctrl*flank))]
}
print(parts)
write_precise(parts,file.path(out,"core_subwindows.tsv"))

# 90g.3  Compare all matched pools, with their uncertainty ----------------
# SEs are combined as if independent for this diagnostic. They need not
# be independent when the same mice contribute to both methods.
members <- fread(cohort)
matched <- members[,.(tags=paste(tag,collapse=","),n=.N),by=.(sample,em_sample)]
stopifnot(nrow(matched)==8L,all(matched$n==3L),!anyDuplicated(matched$sample),
          !anyDuplicated(matched$em_sample))
evoc <- rates[assay=="evoC_CG" & stage=="adult",.(sample=library,evoc=retention,evoc_se=se_log,
             evoc_upper=ret_hi,evoc_one_intact=(2*pooled_labelled_mut_retention+1)/3,
             evoc_one_het=(5*pooled_labelled_mut_retention+1)/6)]
deep <- rates[assay=="deep_EMseq_CH_features",.(em_sample=library,em=retention,em_se=se_log,
             em_upper=ret_hi,em_one_intact=(2*pooled_labelled_mut_retention+1)/3,
             em_one_het=(5*pooled_labelled_mut_retention+1)/6)]
matched <- merge(matched,evoc,by="sample",all=TRUE)
matched <- merge(matched,deep,by="em_sample",all=TRUE)
matched <- merge(matched,parts[,.(sample=library,core_EMspan)],by="sample",all=TRUE)
stopifnot(nrow(matched)==8,!anyNA(matched))
matched[,`:=`(log_difference=log(evoc/em),shared_log_difference=log(core_EMspan/em),
              combined_se=sqrt(evoc_se^2+em_se^2))]
matched[,z:=log_difference/combined_se]
# The short report shows both retentions to three decimal places. Check
# how much of the apparent disagreement depends on reading those labels.
matched[,log_from_labels:=log(round(evoc,3)/round(em,3))]
matched[,z_from_labels:=log_from_labels/sqrt(round(evoc_se,3)^2+round(em_se,3)^2)]
print(matched[,.(sample,em_sample,tags,evoc,em,log_difference,shared_log_difference,z)])
write_precise(matched,file.path(out,"matched_pools.tsv"))

# 90g.4  What does pool evidence establish about mouse 3193? ----------------
# Compare a possible intact contribution with the upper limit in both
# assays. Cre carriage can accompany intact Bap1. The extra Atoh1 locus
# alone therefore cannot settle the disputed sample name.
swapped <- fread(tracks)[tag==3193 & mark=="k36me2"]
animal <- merge(swapped,matched,by="sample",all.x=TRUE)
stopifnot(nrow(animal)==1L,grepl("3193",animal$tags))
animal[,`:=`(intact_above_interval=evoc_one_intact>evoc_upper & em_one_intact>em_upper,
             het_above_evoc=evoc_one_het>evoc_upper,het_above_em=em_one_het>em_upper)]
print(animal[,.(prep_name,submitted_label,sample,em_sample,intact_above_interval,het_above_em)])
markers <- fread(file.path(out,"cre_marker_evoc.tsv"))
limits <- markers[,.(control=mean(atoh1_ratio[label=="control"]),mutant=mean(atoh1_ratio[label=="mutant"]),
                     max_control=max(atoh1_ratio[label=="control"]),min_mutant=min(atoh1_ratio[label=="mutant"])),by=stage]
limits[,`:=`(one_carrier=(2*control+mutant)/3,one_without=(2*mutant+control)/3)]
write_precise(animal,file.path(out,"mouse_3193.tsv"))
write_precise(limits,file.path(out,"marker_limits.tsv"))
cat("Saved matched-pool checks in",out,"\n")
