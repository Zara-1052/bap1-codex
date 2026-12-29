# 29_chromhmm/section_29ch12_track_contrasts.R
# Which ChromHMM panels depend on the normalization reference?
# Unit    one library total over state segments or all windows centered on them
# Inputs  29ch11 regional and genome-wide sums in 30 adult libraries
# Outputs pooled and date-level comparisons on both scales, including four-library and date sensitivities
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch12_track_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dest <- file.path(out,"tracks")
signals <- fread(file.path(dest,"library_sums.tsv"),colClasses=list(character=c("date","old_date")))
panels <- data.table(mark=c("H2AK119ub","H2AK119ub","H3K27ac","H3K27me3","H3K27me3","H3K27ac"),
       id=c("S12","S3","S12","S12","S14","S3"),panel=c("1I","1L","2C","4E","4F","4J"))
signals[panels,on=.(mark,id),panel:=i.panel]
signals[is.na(panel),panel:="heatmap exists (not a cited panel)"]
stopifnot(nrow(signals)==120L,!anyDuplicated(signals,by=c("track","state")))

# 29ch12.1  Does the sign of the bivalent H2AK119ub contrast persist? ----
# For segments the denominator is the full readable autosomal signal.
# In the window analysis the numerator can revisit the same base many
# times. Its ratio to total readable signal is a weighted quantity.
contrast <- function(values,groups) {
  log2(mean(values[groups=="mut"])/mean(values[groups=="ctrl"]))
}
bivalent <- signals[panel=="1L"]
bivalent[,share:=seg_sum/readable_total]
print(bivalent[,.(track,genotype,date,seg_sum,readable_total,share)])
cat("Bivalent segment effect on lab and equal-total scales",
    contrast(bivalent$seg_sum,bivalent$genotype),contrast(bivalent$share,bivalent$genotype),"\n")

# 29ch12.2  Give each animal a vote and then give each date a vote ----
# The pooled ratio first averages the raw signal or the share in each
# group. The date estimate averages the separate log ratios, including
# only dates represented in both groups. Neither estimates absolute mass.
single_date <- function(x) {
  x[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
       lab=contrast(value,genotype),depth=contrast(share,genotype)),by=.(mark,state,panel,region,date)]
}
summarize_tracks <- function(input) {
  d <- melt(input,id.vars=c("mark","state","panel","track","genotype","date","readable_total"),
      measure.vars=c("seg_sum","win_sum"),variable.name="field",variable.factor=FALSE)
  d[,region:=fifelse(field=="seg_sum","segments","deeptools_windows")]
  d[,share:=value/readable_total]
  combined <- d[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
        lab_pooled=contrast(value,genotype),depth_pooled=contrast(share,genotype)),
          by=.(mark,state,panel,region)]
  combined[,offset_pooled:=lab_pooled-depth_pooled]
  by_date <- single_date(d)
  dates <- by_date[n_ctrl>0 & n_mut>0,.(n_dates=.N,lab_dated=mean(lab),depth_dated=mean(depth),
        depth_dated_min=min(depth),depth_dated_max=max(depth),depth_dates_negative=sum(depth<0)),
          by=.(mark,state,panel,region)]
  result <- merge(combined,dates,by=c("mark","state","panel","region"))
  list(inputs=d,effects=result,dates=by_date)
}
current <- summarize_tracks(signals)
print(current$effects[panel %in% panels$panel,.(panel,region,lab_pooled,depth_pooled,depth_dates_negative,n_dates)])
write_precise(current$inputs,file.path(dest,"individual.tsv"))
write_precise(current$effects,file.path(dest,"state_genotype_scale.tsv"))
write_precise(current$dates,file.path(dest,"date_effects.tsv"))

# 29ch12.3  Preserve two historical details separately ----
# The first analysis used number-based H3K27me3 dates. In addition,
# the 4 v 4 sensitivity reread sums rounded to six significant digits.
# Neither step recovers the January 8 matrix. Section 04 reads it directly.
previous <- copy(signals)
previous[,date:=old_date]
historical <- summarize_tracks(previous)
past_dates <- historical$dates[mark=="H3K27me3"]
now_dates <- current$dates[mark=="H3K27me3"]
changes <- merge(past_dates,now_dates,by=c("mark","state","panel","region","date"),
                 suffixes=c("_number","_identity"))
changes[,difference:=depth_identity-depth_number]
print(head(changes[abs(difference)>0]))
write_precise(changes,file.path(dest,"corrected_me3_dates.tsv"))
write_precise(historical$effects,file.path(dest,"number_based_dates.tsv"))
few <- signals[mark=="H2AK119ub" & replicate<=4L]
exact <- summarize_tracks(few)
rounded <- copy(few)
columns <- c("readable_total","seg_sum","win_sum")
rounded[,(columns):=lapply(.SD,function(z) as.numeric(sprintf("%.6g",z))),.SDcols=columns]
old_subset <- summarize_tracks(rounded)
effect <- old_subset$effects
effect[,libraries:="Ctrl1-4 v Mut1-4"]
print(exact$effects[panel=="1L"])
cat("Largest 4 v 4 shift from rounded signals",max(abs(exact$effects$depth_pooled-effect$depth_pooled)),"\n")
write_precise(effect,file.path(dest,"four_by_four_printed.tsv"))
write_precise(exact$effects,file.path(dest,"four_by_four_current.tsv"))
write_precise(exact$dates,file.path(dest,"four_by_four_dates.tsv"))
cat("Saved pooled, date and earlier estimates in",dest,"\n")
