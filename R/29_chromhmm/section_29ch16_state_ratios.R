# 29_chromhmm/section_29ch16_state_ratios.R
# What remains after any library-wide normalization cancels?
# Unit    a within-animal ratio of two state measurements before comparing genotypes
# Inputs  29ch14 midpoint counts, 29ch04 heatmap assignments, 28v calibration interval
# Outputs paired ratio inputs, date effects, label-specific matrix contrasts and absolute-scale scenarios
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch16_state_ratios.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dest <- file.path(out,"fragments")
samples <- fread(file.path(dest,"fragment_counts.tsv"),colClasses=list(character="date"))
heatmaps <- fread(file.path(out,"matrix_assignments.tsv"))
calibration <- fread("28_spike/tables/expansion/contrasts.tsv")[mark=="H2AK119ub" & unit=="date"]
samples[,label:=sub("Late","",public_name)]
mutant_effect <- function(values,groups) log2(mean(values[groups=="mut"])/mean(values[groups=="ctrl"]))
# The common factor must cancel inside each animal. A ratio of group
# sums would assign different weights to animals in different groups.
ratio <- samples$S3_seg/samples$S2_seg
from_depth <- (samples$S3_seg/samples$tot_auto)/(samples$S2_seg/samples$tot_auto)
stopifnot(max(abs(ratio-from_depth))<1e-12)
print(data.table(label=samples$label,S3=samples$S3_seg,S2=samples$S2_seg,ratio=ratio))
cat("S3 relative to S2",mutant_effect(ratio,samples$genotype),"log2\n")

# 29ch16.1  Compare bivalent counts with three alternative states ----
settings <- CJ(contrast=c("S3/S2","S3/S12","S3/S14","S2/S12"),region=c("seg","win"),sorted=FALSE)
records <- list()
for (i in seq_len(nrow(settings))) {
  test <- settings[i]
  states <- strsplit(test$contrast,"/",fixed=TRUE)[[1]]
  top <- samples[[paste(states[1],test$region,sep="_")]]
  bottom <- samples[[paste(states[2],test$region,sep="_")]]
  records[[i]] <- data.table(contrast=test$contrast,region=test$region,
    label=samples$label,genotype=samples$genotype,date=samples$date,numerator=top,denominator=bottom,
    ratio=top/bottom)
}
individual <- rbindlist(records)
pooled <- individual[,.(pooled_6v6=mutant_effect(ratio,genotype)),by=.(contrast,region)]
dates <- individual[,.(estimate=mutant_effect(ratio,genotype)),by=.(contrast,region,date)]
setorder(dates,contrast,region,date)
by_date <- dates[,.(dates_negative=sum(estimate<0),
         dated=paste(sprintf("%s:%+.4f",date,estimate),collapse=";")),by=.(contrast,region)]
estimates <- merge(pooled,by_date,by=c("contrast","region"))
print(estimates)
write_precise(individual,file.path(dest,"ratio_inputs.tsv"))
write_precise(estimates,file.path(dest,"scale_free.tsv"))
write_precise(dates,file.path(dest,"ratio_dates.tsv"))

# 29ch16.2  Do the two stored heatmap versions give the same ratio? ----
# Use just the state-3 file in each version, excluding the redundant
# matrix labeled state12_bivalent. Pair sample labels within each
# version. The original study read its written six-digit means.
matrices <- heatmaps[mark=="H2AK119ub" & id %in% c("S2","S3","S12") &
                       !grepl("state12_bivalent",matrix)]
matrices[,set:=fifelse(startsWith(matrix,"matrix_addison"),"addison","Bullarda")]
stopifnot(!anyDuplicated(matrices,by=c("set","id","label")))
fragments <- individual[region=="win" & contrast %in% c("S3/S2","S3/S12")]
fragments[,region:="window"]
subset <- fragments[grepl("[1-4]$",label)]
fragment_versions <- rbind(fragments[,.(contrast,label,region,genotype,ratio,source="fragments_6v6")],
                  subset[,.(contrast,label,region,genotype,ratio,source="fragments_4v4")])
outcomes <- list()
for (precision in c("printed","full")) {
  d <- copy(matrices)
  if (precision=="printed")
    d[,c("window","centre"):=lapply(.SD,function(x) as.numeric(sprintf("%.6g",x))),.SDcols=c("window","centre")]
  long <- melt(d,id.vars=c("label","set","id","genotype"),measure.vars=c("window","centre"),
             variable.name="region",variable.factor=FALSE)
  wide <- dcast(long,label+set+region+genotype~id,value.var="value")
  stopifnot(!anyNA(wide))
  paired <- rbind(wide[,.(contrast="S3/S12",label,region,genotype,ratio=S3/S12,source=paste0("matrix_",set))],
                  wide[,.(contrast="S3/S2",label,region,genotype,ratio=S3/S2,source=paste0("matrix_",set))])
  pairs <- rbind(paired,fragment_versions)
  outcomes[[precision]] <- pairs[,.(n=.N,log2_mut_ctrl=mutant_effect(ratio,genotype)),by=.(contrast,source,region)]
}
print(outcomes$full)
write_precise(outcomes$printed,file.path(dest,"matrix_scale_free.tsv"))
write_precise(outcomes$full,file.path(dest,"matrix_full_precision.tsv"))

# 29ch16.3  The E. coli estimate is an illustrative additional shift ----
# Propagate the four-date endpoints as in the review. These bounds
# describe uncertainty in the added factor alone. They do not provide
# an interval for bivalent signal or a measured absolute amount.
base <- fread(file.path(dest,"fragment_share_effects.tsv"))[state=="S3" & denominator=="tot_auto"]
conditional <- base[,.(region,depth_pooled_6v6)]
conditional[,c("illustration","lower","upper"):=list(depth_pooled_6v6+calibration$mean,
                   depth_pooled_6v6+calibration$lo,depth_pooled_6v6+calibration$hi)]
print(conditional)
write_precise(conditional,file.path(dest,"bivalent_offset_scenario.tsv"))
cat("Saved within-animal ratios and illustrative shift in",dest,"\n")
