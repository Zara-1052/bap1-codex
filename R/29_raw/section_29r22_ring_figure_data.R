# 29_raw/section_29r22_ring_figure_data.R
# What is plotted for the 54 adult acquisitions and the remaining summits?
# Unit    a summit, a P12 category, a RING1B event rate or a log2 relative contrast
# Inputs  29r04 individual signals, 29j01 threshold, 29r05 rates, 29r07 estimates and 29r21 early histories
# Outputs 29_raw/tables/history/ plotted coordinates, original limits, P12 bar lengths, event rates and Welch limits
# From research/R in mariner_env run
# Rscript 29_raw/section_29r22_ring_figure_data.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_raw/tables/history"
raw <- "29_raw/tables"
d <- fread(file.path(raw,"ring_site_support.tsv.gz"))
ref <- fread("29_joint/tables/joint_references.tsv")
threshold <- ref[group=="reference" & quantile==.1,threshold]
history <- fread(file.path(out,"history_overview.tsv"))
rates <- fread(file.path(raw,"ring_rates.tsv"))
effects <- fread(file.path(raw,"ring_robustness.tsv.gz"))

# 29r22.1  Keep low signal dots visible on logarithmic axes ----
# The first plot used fixed lower bounds. The revision lowers either
# endpoint if needed to include the lowest positive measurement.
stopifnot(nrow(d)==4752L,sum(d$relative_new)==54L,sum(d$ring_gain)==94L,
          sum(d$relative_new & d$ring_gain)==19L,all(d$ref_mut>0),all(d$ref_ctrl>0))
labels <- c("Neither event","RING1B gain","New H3K27me3 peak","Both events")
points <- d[,.(landmark,ref_ctrl,ref_mut,relative_new,ring_gain)]
points[,group:=labels[1L+as.integer(ring_gain)+2L*as.integer(relative_new)]]
points[,log_control:=log10(ref_ctrl)]
points[,log_mutant:=log10(ref_mut)]
limits <- data.table(version=c("initial","full"),
    xmin=c(.0008,min(.0008,min(d$ref_ctrl)*.8)),xmax=1.1,
    ymin=c(.0018,min(.0018,min(d$ref_mut)*.8)),ymax=3.5,reference=threshold)
for (i in seq_len(nrow(limits))) {
  bounds <- limits[i]
  visible <- points$ref_ctrl>=bounds$xmin & points$ref_ctrl<=bounds$xmax &
             points$ref_mut>=bounds$ymin & points$ref_mut<=bounds$ymax
  points[,(bounds$version):=visible]
}
print(points[,.(n=.N,excluded_initial=sum(!initial),excluded_final=sum(!full)),by=group])
write_precise(points,file.path(out,"plot_ring_points.tsv.gz"))
write_precise(limits,file.path(out,"plot_ring_limits.tsv"))

# 29r22.2  Reconcile mutually exclusive P12 outcomes with all 54 sites ----
# The first segment requires a gain in all eight analysis definitions.
# The second counts remaining primary gain calls. A primary gain
# uses date adjustment and the autosomal high-quality depth.
history_order <- c("new_P12_both","new_P12_new","new_P12_neither")
x <- history[match(history_order,group)]
stopifnot(sum(x$n)==54L,sum(x$raw_gain)==43L,sum(x$always_gain)==35L)
early <- x[,.(group,n,all_eight=always_gain,other_gain=raw_gain-always_gain,no_gain=n-raw_gain)]
segments <- melt(early,id.vars=c("group","n"),variable.name="definition",value.name="sites")
segments[,right:=cumsum(sites),by=group]
segments[,left:=right-sites]
segments[,label_x:=(left+right)/2]
segments[,y:=4L-match(group,history_order)]
print(segments)
write_precise(segments,file.path(out,"plot_ring_history.tsv"))

# 29r22.3  Plot fractions and abundance on distinct scales ----
# The fractions use every site. The three abundance estimates
# use the primary RING1B libraries and their Welch intervals.
endpoints <- c("ring_gain","map30_both_strict","map30_plus")
show <- rates[subset=="primary"][match(endpoints,endpoint)]
stopifnot(all(show$n_case==54L),all(show$n_other==4698L))
bars <- rbind(show[,.(endpoint,population="new",events=events_case,n=n_case)],
              show[,.(endpoint,population="other",events=events_other,n=n_other)])
bars[,percent:=100*events/n]
bars[,y:=4-match(endpoint,endpoints)+ifelse(population=="new",.13,-.13)]
models <- c("unweighted","simple","other_control")
selected <- effects[mode=="map30" & measure=="mean" & scope=="all"][match(models,adjustment)]
contrasts <- selected[,.(adjustment,estimate,welch_low,welch_high)]
contrasts[,y:=4L-match(adjustment,models)]
print(bars)
print(contrasts)
write_precise(bars,file.path(out,"plot_ring_frequency.tsv"))
write_precise(contrasts,file.path(out,"plot_ring_strength.tsv"))
cat("Saved the four plotting tables and both axis versions under",out,"\n")
