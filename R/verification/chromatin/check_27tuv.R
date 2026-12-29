# verification/chromatin/check_27tuv.R
# Confirm every value, label and group from the four ESC panels. The
# historical expanded comparison did not run. Test the available EV
# portions of its helper calculations against 27i–m. Numerical bounds
# are 1e-12 for plotted fractions and 1e-9 for fitted contrasts.
# Working directory: research/R
# Rscript verification/chromatin/check_27tuv.R
source("verification/chromatin/compare_tables.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_assignments.R")
source("27_esc/esc_effects.R")
source("29_polycomb/overlap_weights.R")
source("27_esc/planned_esc.R")
root <- "27_esc/tables"
ref <- "../investigations/ub_composition/esc_control/results"
pair <- fread(file.path(ref,"pair_effects.tsv"))[mode=="all" & mask=="esc"]
jk <- fread(file.path(ref,"contrasts.tsv"))[mode=="all" & mask=="esc" & contrast=="me3_only-quiet"]
dates <- fread(file.path(ref,"cerebellum_date_effects_used.tsv"),colClasses=list(character="date"))
points <- fread(file.path(root,"plot/points.tsv"))
means <- fread(file.path(root,"plot/means.tsv"))
bars <- fread(file.path(root,"plot/omission_ranges.tsv"))
labels <- c("me3_only","ub_other","flank","active","quiet_genic","quiet_inter")
stopifnot(!anyDuplicated(points,by=c("panel","series","group","observation")))
for (i in seq_len(nrow(points))) {
  r <- points[i]
  if (r$panel=="D") {
    position <- if (r$series=="adult") 1 else if (r$series=="input") 2 else 6-match(r$group,c("ub","tri","di"))
    if (r$series=="share") value <- jk[mark==r$group & pair==r$observation,estimate]
    if (r$series=="input") value <- pair[mark=="input" & group=="me3_only",log2_share]-pair[mark=="input" & group=="quiet",log2_share]
    if (r$series=="adult") value <- dates[date==r$observation,get("me3_only-quiet")]
  } else {
    position <- 7-match(r$group,labels)+if(r$series=="share").14 else -.14
    if (r$series=="adult") value <- dates[date==r$observation][[r$group]]
    else {
      assay <- if(r$panel=="B") "tri" else "ub"
      p <- pair[mark==assay & pair==r$observation & group==r$group]
      value <- if(r$series=="spike") p$log2_rx else p$log2_share
    }
  }
  if (length(value)!=1L || abs(position-r$y)>1e-12 || abs(value-r$value)>1e-12) {
    print(r)
    stop("Plot membership disagreement at row ",i)
  }
}
stopifnot(nrow(points)==95L)
expected <- points[panel!="D" | series=="adult",.(value=mean(value),n=.N),by=.(panel,series,group,y)]
compare_tables("27_figure_means",means,expected,c("panel","series","group"),c("value","y"),1e-12)
compare_tables("27_figure_bars",bars[,.(group,symbol,minimum,maximum)],
          jk[,.(group=mark,symbol=pair,minimum=chrom_min,maximum=chrom_max)],
          c("group","symbol"),c("minimum","maximum"),1e-12)
cat("Verified 95 points and all within-class summary positions\n")

# The supplementary unweighted calculation is possible on the EV runs
# only. Recalculate all EV event numerators from independent positions.
panel <- esc_panel()
measure <- fread(file.path(root,"planned/ev_only/distributions.tsv"))
rates <- fread(file.path(root,"planned/ev_only/rates.tsv"))
choices <- esc_choices(panel)
for(i in seq_len(nrow(measure))) {
  row <- measure[i]
  x <- choices[[row$selection]]
  matched <- paired_rows(panel,"EV",row$mark)
  signal <- esc_change(panel,row$mark,scale=row$scale)[x,,drop=FALSE]
  total <- panel$counts[x,matched$first,drop=FALSE]+panel$counts[x,matched$second,drop=FALSE]
  ranking <- esc_change(panel,"di")[x,row$split]
  if (row$mark=="di") {
    signal <- signal[,3L-row$split,drop=FALSE]
    total <- total[,3L-row$split,drop=FALSE]
  }
  use <- if (row$group=="higher_K36") ranking>=row$right else ranking<=row$left
  hit <- rowSums(total)>0L & use
  score <- rowMeans(signal)
  stopifnot(sum(use)==row$n,sum(use & !hit)==row$zero_pairs,
     sum(hit & score>0)==row$gain,sum(hit & score<0)==row$loss,
     sum(hit & score>1)==row$large_gain,sum(hit & score< -1)==row$large_loss)
}
stopifnot(all(rates$events_case<=rates$n_case),all(rates$events_other<=rates$n_other))
plan <- fread(file.path(root,"planned/collection_sizes.tsv"))
stopifnot(all(plan$available==14L),identical(plan$missing,c(0L,15L,29L,35L,47L)))
observed <- fread(file.path(root,"sources/empty_vector.tsv"))
assembled <- larger_panel(observed,"",phase="ev")
stopifnot(identical(assembled$counts,panel$counts),all(assembled$log==panel$log))
flag <- tryCatch(larger_design(assembled,"local",1L),BalanceFailure=function(e)conditionMessage(e))
stopifnot(identical(flag,"Missing quantitative control wt ac"))
raw <- larger_fit(assembled,choices$active_upper,"raw")
original <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))
stopifnot(max(abs(raw$weights-original[["active_upper raw"]]$weights))<1e-12)
plain <- compare_planned(assembled,raw$weights)
est <- change_interval(plain$estimates)
old <- fread(file.path(root,"effects/conway_ev_50_all_effects.tsv.gz"))[model=="raw" &
        selection=="active_upper" & summary!="rx_difference",
        .(summary,assay=mark,outcome=contrast,estimate,low=chr_low,high=chr_high,min_delete,max_delete)]
compare_tables("27_planned_raw",est,old,c("summary","assay","outcome"),
               c("estimate","low","high","min_delete","max_delete"),1e-9)
cat(nrow(measure),"EV distribution checks. No non-vector ChIP counts used.\n")
