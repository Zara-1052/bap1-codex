# 91_alignment/section_91d_class_changes.R
# Which chromatin classes change when quality or duplication filters change?
# Unit  pooled genotype within a collection date or laboratory replicate pair
# Inputs  all library count files from 91c and their 91a group assignments
# Outputs  91_alignment/tables/{class_*,lowmapq_*,library_qc*,span_*}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91d_class_changes.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
out <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
libraries <- fread(file.path(original_panel,"libraries.tsv"),colClasses="character")
measurements <- file.path(out,"filters",paste0(libraries$lib,".rds"))
names(measurements) <- libraries$lib
targets <- c(class_names[1:7],"quiet","ov_up","ov_down","ov_invariant")
signal <- paste0("n_",targets)

# 91d.1  Start with the read and fragment distributions --------------------
# The denominator for quality and duplication is all autosomal pairs,
# including fragments in unreadable bins. Missing mates and unmapped
# records in the starting BAM have already been counted separately.
qc <- rbindlist(lapply(measurements,function(path) readRDS(path)$qc))
qc[libraries,on="lib",`:=`(mark=i.mark,genotype=i.genotype,pair=i.pair)]
stopifnot(!anyNA(qc$mark),nrow(qc)==nrow(libraries),!anyDuplicated(qc$lib))
print(qc[mark=="RING1B_adult",.(lib,n_pairs_autosomal,frac_mapq_lt15,dup_frac_allmapq)])
metrics <- c("frac_mapq_lt10","frac_mapq_lt15","frac_mapq_lt30","dup_frac_allmapq",
             "frac_span_ge450","frac_span_lt120","median_span")
qc_group <- qc[,lapply(.SD,mean),by=.(mark,genotype),.SDcols=metrics]
qc_pair <- qc[,lapply(.SD,function(x) mean(x[genotype=="mut"])-mean(x[genotype=="ctrl"])),
              by=.(mark,pair),.SDcols=metrics]
write_precise(qc,file.path(out,"library_qc.tsv"))
write_precise(qc_group,file.path(out,"library_qc_by_genotype.tsv"))
write_precise(qc_pair,file.path(out,"library_qc_mut_minus_ctrl_by_pair.tsv"))

# 91d.2  Estimate the possible upper tail beyond the aligner's cap ----------
# A log-linear decline fitted at the centers of 10 bp bins is speculative.
# The exponential integral is an extrapolation, not observed discarded reads.
tail_start <- seq(350L,490L,by=10L)
histograms <- melt(qc,id.vars=c("lib","mark","genotype","pair","n_pairs_autosomal","frac_span_ge450"),
                   measure.vars=paste0("h",tail_start),variable.name="bin",value.name="fragments")
histograms[,midpoint:=as.numeric(sub("h","",bin))+5]
tail_fit <- histograms[fragments>0,{
    fit <- lm(log(fragments)~midpoint)
    a <- coef(fit)[1]
    b <- coef(fit)[2]
    expected <- if (b<0) exp(a+b*500)/(-b)/10 else NA_real_
    list(frac_450_500=frac_span_ge450[1],decay_per_100bp=exp(b*100),
         extrapolated_frac_gt500=expected/n_pairs_autosomal[1],slope=b,intercept=a)
},by=.(lib,mark,genotype,pair)]
tail_pair <- tail_fit[,.(mutant_minus_control=mean(extrapolated_frac_gt500[genotype=="mut"])-
                                 mean(extrapolated_frac_gt500[genotype=="ctrl"])),by=.(mark,pair)]
print(tail_fit[,.(observed_450=mean(frac_450_500),extrapolated=mean(extrapolated_frac_gt500)),by=.(mark,genotype)])
write_precise(tail_fit,file.path(out,"span_tail_extrapolation.tsv"))
write_precise(tail_pair,file.path(out,"span_pairs.tsv"))

# 91d.3  Separate changes in shares from changes in totals ------------------
# Divide by readable fragments only. Quiet includes both intergenic
# and genic quiet classes. An overlay can touch an unreadable bin.
counts <- rbindlist(lapply(measurements,function(path) readRDS(path)$classes),idcol="lib")
counts[libraries,on="lib",`:=`(mark=i.mark,pair=i.pair,genotype=i.genotype)]
counts[,n_quiet:=n_quiet_inter+n_quiet_genic]
counts[,n_readable:=n_autosomal-n_unreadable]
stopifnot(all(counts$n_readable>0))
pool <- counts[,lapply(.SD,sum),by=.(mark,setting,pair,genotype),.SDcols=c(signal,"n_readable")]
demo <- pool[mark=="H2AK119ubLate" & setting=="F0" & pair=="2024-07-25"]
print(demo[,.(genotype,n_me3_only,n_quiet,n_readable,share=n_me3_only/n_readable)])
cat("July log2 ratio",log2(demo[genotype=="mut",n_me3_only/n_readable]/
                            demo[genotype=="ctrl",n_me3_only/n_readable]),"\n")
pair_keys <- c("mark","setting","pair")
control <- pool[genotype=="ctrl"]
mutant <- pool[genotype=="mut"]
unpaired <- rbind(control[!mutant,on=pair_keys],mutant[!control,on=pair_keys])
paired <- merge(control,mutant,by=pair_keys,suffixes=c("_ctrl","_mut"))
effects <- paired[,..pair_keys]
for (name in targets) {
    sc <- paired[[paste0("n_",name,"_ctrl")]]/paired$n_readable_ctrl
    sm <- paired[[paste0("n_",name,"_mut")]]/paired$n_readable_mut
    set(effects,j=name,value=log2(sm/sc))
    set(effects,j=paste0("ctrlshare_",name),value=sc)
}
effects[,me3_minus_quiet:=me3_only-quiet]
write_precise(counts,file.path(out,"class_counts.tsv"))
write_precise(unpaired,file.path(out,"class_unpaired.tsv"))
write_precise(effects,file.path(out,"class_effects_by_pair.tsv"))

# 91d.4  Is the shift consistent across pairs? -------------------------------
# Evaluate settings against all proper pairs and separately against Q15.
# A change in pooled shares is not a new biological replicate.
classes <- c(setdiff(targets,"ov_invariant"),"me3_minus_quiet")
long <- melt(effects,id.vars=pair_keys,measure.vars=classes,variable.name="class",value.name="effect",
             variable.factor=FALSE)
baseline <- long[setting %in% c("F0","Q15"),.(mark,pair,class,baseline=setting,reference=effect)]
changes <- merge(long,baseline,by=c("mark","pair","class"),allow.cartesian=TRUE)
changes[,delta:=effect-reference]
deltas <- changes[,.(n_pairs=.N,effect_mean=mean(effect),delta_mean=mean(delta),
                      delta_min=min(delta),delta_max=max(delta),delta_absmax=max(abs(delta))),
                   by=.(baseline,mark,setting,class)]
compact <- dcast(deltas[baseline=="F0" & setting %in% c("F0","Q10","Q15","Q30","D","Q30D")],
                 mark+class~setting,value.var="effect_mean")
compact[,Q30D_minus_F0:=Q30D-F0]
print(compact[order(-abs(Q30D_minus_F0))][1:6])
write_precise(changes,file.path(out,"class_pair_deltas.tsv"))
write_precise(deltas,file.path(out,"class_filter_deltas.tsv"))
write_precise(compact,file.path(out,"class_effects_compact.tsv"))

# 91d.5  The original composition comment specified controls ----------------
# Its summation included both labels. Recompute both definitions explicitly
# and retain the difference instead of inferring a baseline from that text.
composition <- function(x) {
    result <- x[setting %in% c("F0","L10","L30"),lapply(.SD,sum),by=.(mark,setting),
                .SDcols=paste0("n_",class_names[1:7])]
    fields <- setdiff(names(result),c("mark","setting"))
    total <- rowSums(result[,..fields])
    for (f in fields) set(result,j=f,value=result[[f]]/total)
    result
}
both <- composition(counts)
ctrl <- composition(counts[genotype=="ctrl"])
difference <- copy(both)
for (f in setdiff(names(both),c("mark","setting")))
    set(difference,j=f,value=both[[f]]-ctrl[both,on=.(mark,setting)][[f]])
write_precise(both,file.path(out,"lowmapq_class_composition.tsv"))
write_precise(ctrl,file.path(out,"lowmapq_controls.tsv"))
write_precise(difference,file.path(out,"lowmapq_both_minus_control.tsv"))
cat("Saved quality profiles and",nrow(effects),"paired estimates in",out,"\n")
