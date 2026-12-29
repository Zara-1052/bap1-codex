source("verification/chromatin/discussion/check_display.R")

# All midpoint contrasts use the arithmetic mean of log shares.
# The displayed BigWig contrast is calculated separately.
dates <- fresh("class_dates")
prev <- read_source("../investigations/ub_composition/results/date_effects.tsv")
old <- melt(prev[mark=="H2AK119ubLate"],id.vars="date",
  measure.vars=c("active","me3_only","ov_up","quiet"),variable.name="field",
  value.name="depth",variable.factor=FALSE)
compare_tables("97c03_depth",dates[version=="historical",.(date,field,depth)],old,
               c("date","field"),"depth",1e-13)
dots <- fresh("panel_a")
plot <- read_source("../investigations/ub_composition/results/lab_scale_effects.tsv")
compare_tables("97c03_panel",dots[,.(class,date,lab_scale=percentile,share_scale=coverage_share)],
               plot[class %in% dots$class],c("class","date"),c("lab_scale","share_scale"),1e-12)
orig <- fresh("class_changes")[version=="historical"]
stopifnot(all(orig$dates==4L),orig[field=="active",positive_depth]==4L,
          orig[field=="active",positive_shifted]==3L)
summary <- fresh("relative_enrichment")[version=="both"]
claims <- list()
for (i in 1:4) {
  key <- c("active","ov_up","me3_only","quiet")[i]
  entry <- orig[field==key]
  id <- paste0("N",175+i)
  cells <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]])
  claims <- c(claims,list(
    claim(id,paste(key,"midpoint plus offset"),cells[3],entry$shifted_midpoint,2,"class_changes.tsv",
          explanation="Common measured offset added to midpoint log shares. Not a direct BigWig contrast."),
    claim(id,paste(key,"midpoint depth"),cells[4],entry$depth,if(i<3) 2 else 3,"class_changes.tsv")))
}
active <- orig[field=="active"]
v <- summary$active_vs_quiet
r <- "relative_enrichment.tsv"
claims <- c(claims,list(
  claim("N189","active minus quiet","+0.49",mean(v),2,r),
  claim("N189","approximate percent","40%",100*(2^mean(v)-1),0,r,"percent",
        "About 40 percent. Direct one-place conversion gives 40.8 percent."),
  claim("A4","active minus quiet","+0.49",mean(v),2,r),
  claim("A4","positive dates","four",sum(v>0),-1,r,"dates",target=4),
  claim("A4","minimum date","+0.29",min(v),2,r),
  claim("A4","maximum date","+0.72",max(v),2,r),
  claim("A27","active depth","+0.33",active$depth,2,"class_changes.tsv"),
  claim("A27","active on shifted scale","+0.05",active$shifted_midpoint,2,"class_changes.tsv",
        explanation="Using the plotted tracks directly gives +0.060."),
  claim("A27","average total","−0.276",mean(fresh("date_offsets")$offset),3,"date_offsets.tsv"),
  claim("S20","panel A dates","four",uniqueN(dots$date),-1,"panel_a.tsv","dates",target=4),
  claim("S20n2","panel A dates","four",uniqueN(dots$date),-1,"panel_a.tsv","dates",target=4)))
save_checks("97c03",do.call(rbind,claims))

# Full precision and exact decile support in the original V7 analysis.
density <- fresh("comparable_density")
reference <- read_source("../reviews/opus_audit/code_delegates_1/verify/results/v7_density_unit_summary.tsv")
compare_tables("97c04_matched",
    density[start_rule=="original",.(unit=ifelse(density=="per_bin","per_bin","per_nonN_base"),
      quiet_subset=sub("me3_all vs quiet_","",comparison),decile,n_splits,diff_mean=log2_change)],
    reference[decile %in% 4:7 & n_splits==6,.(unit,quiet_subset,decile,n_splits,diff_mean)],
    c("decile","unit","quiet_subset"),"diff_mean",1e-12,thresholds=list(diff_mean=0))
values <- density[start_rule=="original",log2_change]
local <- fresh("local_domains")
r <- "comparable_density.tsv"
rows <- list(
   claim("N350","minimum loss magnitude","0.28",-max(values),2,r),
   claim("N350","maximum loss magnitude","0.41",-min(values),2,r),
   claim("N352","least relative loss","18",100*(1-2^max(values)),0,r,"percent"),
   claim("N352","largest relative loss","25%",100*(1-2^min(values)),0,r,"percent"))
save_checks("97c04",do.call(rbind,rows))
# Apply the documented set formula to the original per-peak inputs.
p <- "../investigations/ub_composition/specific/results"
raw <- read_source(file.path(p,"peaks_me3.tsv.gz"))
depth <- read_source(file.path(p,"date_shifts.tsv"))
new <- local[start_rule=="original" & release=="local"]
for (i in seq_len(nrow(new))) {
  stamp <- new$date[i]
  j <- match(stamp,depth$date)
  ok <- !as.logical(raw$cre) & raw$T>=new$min_abundance[i] &
         is.finite(raw[[paste0("off_local250_",stamp)]])
  c0 <- raw[[paste0("c_",stamp)]][ok]
  m <- raw[[paste0("m_",stamp)]][ok]
  adjacent <- raw[[paste0("off_local250_",stamp)]][ok]
  adjustment <- sum(c0*2^adjacent)*depth$N_mut[j]/depth$N_ctrl[j]
  effect <- log2(sum(m)/adjustment)
  stopifnot(sum(ok)==new$n[i],sum(m)==new$observed[i],sum(c0)==new$control[i],
            abs(effect-new$domain_vs_local[i])<1e-12)
}
print(local[,.(min=min(domain_vs_local),max=max(domain_vs_local)),
           by=.(release,start_rule,min_abundance)])
stopifnot(all(local$domain_vs_local>0))
