# 24_scale/section_24b_class_shifts.R
# Which apparent H2AK119ub losses arise from the plotting scale?
# Unit: one plotting track, followed by a collection date within assay.
# Inputs: 24a signal integrals, historical and corrected identities.
# Outputs: class totals, log2 effects and scale differences in tables/.
# Working directory: research/R
# Rscript 24_scale/section_24b_class_shifts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- "24_scale/tables"
tracks <- fread(file.path(out,"track_totals.tsv"),integer64="double",colClasses=list(character="new_date"))
fields <- c(class_names,"readable","quiet")

# 24b.1  Keep the original H2AK119ub integrals separate from the other marks ----
# The library-share contrast averages logs of per-library ratios.
# The plotted-track contrast takes the log of the two arithmetic means.
# A small discrepancy between these summaries is therefore possible even
# when two preparations differ by a common multiplicative factor.
ub <- tracks[mark=="H2AK119ub"]
sums <- cbind(ub[,.(lib=sub(".bw$","",sub("^H2AK119ub","",track)),
                    genotype=ifelse(genotype=="ctrl","Ctrl","Mut"),date=new_date)],ub[,..fields])
print(sums[,.(lib,date,readable,me3_only,quiet)])
write_precise(sums,file.path(out,"lab_scale_class_sums.tsv"))
scale_comparison <- function(x,categories) {
  treated <- which(tolower(x$genotype)=="mut")
  ctrl <- which(tolower(x$genotype)=="ctrl")
  rbindlist(lapply(categories,function(k) {
    level <- x[[k]]
    raw <- log2(mean(level[treated])/mean(level[ctrl]))
    ratio <- log2(level/x$readable)
    share <- mean(ratio[treated])-mean(ratio[ctrl])
    data.table(class=k,lab_scale=raw,share_scale=share)
  }))
}
categories <- c("readable","me3_only","quiet","quiet_inter","quiet_genic","active","flank","ub_other")
dates <- sums[,scale_comparison(.SD,categories),by=date]
print(dates[,.(lab=mean(lab_scale),share=mean(share_scale)),by=class])
write_precise(dates,file.path(out,"lab_scale_effects.tsv"))
offsets <- dates[class=="readable",.(date,offset=lab_scale)]
diagnostic <- merge(dates,offsets,by="date")
diagnostic[,change_of_scale:=lab_scale-share_scale]
diagnostic[,residual_to_total:=change_of_scale-offset]
write_precise(diagnostic,file.path(out,"class_scale_difference.tsv"))

# 24b.2  Repeat the original pooled comparison for ac, me3 and ATAC ----
# These pooled means omit date matching and can differ from 24a.
other <- tracks[mark!="H2AK119ub"]
other_sums <- cbind(other[,.(mark,lib=track,genotype)],other[,..fields])
other_effects <- other_sums[,{
  z <- scale_comparison(.SD,c("readable","active","flank","ub_other","quiet","me3_only"))
  n_mutant <- sum(genotype=="mut")
  n_control <- sum(genotype=="ctrl")
  z[,c("n_mut","n_ctrl"):=list(n_mutant,n_control)]
  z
},by=mark]
setnames(other_effects,c("lab_scale","share_scale"),c("lab_scale_pooled","share_scale_pooled"))
print(other_effects[class=="readable"])
write_precise(other_sums,file.path(out,"lab_scale_other_marks_sums.tsv"))
write_precise(other_effects,file.path(out,"lab_scale_other_marks.tsv"))
cat("Saved pooled and date-matched scale comparisons in",out,"\n")
