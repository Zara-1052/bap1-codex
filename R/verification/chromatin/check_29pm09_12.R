source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/parmar_method/results"
out <- "29_parmar_method/tables"
verify <- file.path(dirname(reference),"verify/results")
source("verification/chromatin/replay_29pm.R")
path <- file.path(out,"fits")
scratch <- tempfile("pm_models_")
dir.create(scratch)
trace <- "../investigations/ub_composition/lab_trace/results"
design <- readRDS(file.path(path,"adult_design.rds"))
summaries <- record(path,"call_summary.tsv")
grids <- record(path,"global_ratio_sweep.tsv")
other <- record(path,"mean_calls.tsv")
midpoints <- record(path,"fragment_calls.tsv")
scales <- new("normalizers.tsv",chars="date")
part <- scales[,.(lib,date,genotype,T_rnorm_total_readable=plotted,depth_factor,log2_depth_factor)]
compare_tables("29pm09_factors",part,old("scale_factors.tsv",chars="date"),"lib",names(part)[4:6],1e-13,1e-13)
offsets <- new("offsets.tsv")
date_offsets <- dcast(offsets[date!="mean_by_date"],date~basis,value.var="offset")
past <- new("history/withdrawn_and_corrected.tsv")
welch <- new("history/invalid_welch.tsv")
stopifnot(all(round(date_offsets$track_total,4)==c(-.2987,-.4348,-.1695,-.2001,-.2455)),
   all(round(date_offsets$me3late_per_cpm,4)==c(-.3141,-.4056,-.1657,-.2002,-.2419)),
   all(round(date_offsets$pcgenes_per_cpm,4)==c(-.2940,-.4259,-.1670,-.1947,-.2406)),
   all(round(past$withdrawn,4)==c(.3281,-.2371,-.5251,-.0432,-.1743)),
   round(welch$t,5)==-.88882,round(welch$df,4)==9.4445,round(welch$p,4)==.3962,
   round(welch$low,7)==-.6146358,round(welch$high,7)==.2661013)
may <- new("may_2025_shift.tsv")
may_factors <- new("may_2025_factors.tsv")
totals <- new("track_totals.tsv")[source=="rpkm_input"]
stopifnot(all(round(may$all_log2,4)==c(-.2001,.0351)),all(round(may$readable_log2,4)==c(-.2001,.0351)),
  all(round(may_factors$factor,4)==c(.6455,.5714,.5394,.4935)),
  all(round(totals$p99_nonzero,6)==c(14.741700,17.146099,18.071899,19.279100)),
  all(signif(totals$T_all,7)==c(3.301160e9,3.531558e9,3.428447e9,3.570006e9)),
  all(signif(totals$T_readable,7)==c(3.250567e9,3.478198e9,3.376392e9,3.515486e9)))
cat("Per-date, pooled, withdrawn and direct RPKM checks passed\n")

# The verifier writes its midpoint table to its own input folder. Give
# it private copies of the exact inputs and a new, empty output path.
for (name in c("fragment_totals.tsv","track_totals.tsv",
       paste0(c("me3late","pcgenes"),"_fragment_counts.tsv.gz"),
       paste0(c("me3late","pcgenes"),"_region_means.tsv.gz"))) {
  stopifnot(file.copy(file.path(verify,name),file.path(scratch,name)))
}
mid_replay <- replay_models("verify/code/fragment_limma.R",scratch)
compare_tables("29pm12_midpoints",midpoints,record(verify,"fragment_verify_calls.tsv"),"set",
    c("median_FC","frac_FC_neg","median_counts_ctrl"),1e-12,1e-12)
panels <- c("me3late","pcgenes")
for (panel in panels) {
  input_files <- c(file.path(reference,paste0(panel,"_parmar_sums.tsv.gz")),
       file.path(trace,"factors.tsv"),panel,scratch,
       file.path(trace,paste0("region_sums_",panel,"_frag_q30u.tsv.gz")))
  original <- replay_models("code/parmar_limma_scales.R",input_files)
  means <- replay_models("verify/code/limma_verify.R",
       c(file.path(verify,paste0(panel,"_region_means.tsv.gz")),file.path(verify,"track_totals.tsv"),panel,scratch))
  # For eBayes and lowess fits, 2e-10 absolute plus 1e-10 relative
  # accommodates numerical error propagated from the nominal text
  # precision. Check all sign and P/FDR decisions independently.
  data <- readRDS(file.path(path,paste0(panel,".rds")))
  grid <- readRDS(file.path(path,paste0(panel,"_sweep.rds")))
  mean_fits <- readRDS(file.path(path,paste0(panel,"_mean.rds")))
  mid <- readRDS(file.path(path,paste0(panel,"_midpoint.rds")))
  a <- old(paste0(panel,"_call_summary.tsv"))
  b <- old(paste0(panel,"_global_ratio_sweep.tsv"))
  c <- record(verify,paste0(panel,"_verify_calls.tsv"))
  numerical <- c("median_FC_ratio_of_means","frac_FC_negative","median_limma_logFC",
               "aggregate_log2_ratio_of_sums","prior_df","s2_prior")
  compare_tables(paste0("29pm10_calls_",panel),summaries[regions==panel],a,"scale",
       numerical,2e-10,1e-10)
  compare_tables(paste0("29pm11_counts_",panel),grids[regions==panel],b,"scale",
       c(numerical,"c_log2_mut_total_vs_depth"),2e-10,1e-10)
  compare_tables(paste0("29pm12_calls_",panel),other[set==panel],c,"scale",
       c("median_FC","frac_FC_neg","median_limma_logFC","log2_ratio_summed"),2e-10,1e-10)
  stored <- record(path,paste0(panel,"_region_results.tsv.gz"))
  expected <- old(paste0(panel,"_region_results.tsv.gz"))
  fields <- names(expected)
  comparison <- c("FC_ratio_of_means","limma_logFC","AveExpr","t","P.Value","adj.P.Val")
  compare_tables(paste0("29pm10_effects_",panel),stored[,..fields],expected,c("scale","region"),
      comparison,2e-10,1e-10,thresholds=list(FC_ratio_of_means=c(0,-log2(1.5),log2(1.5)),
           limma_logFC=0,t=0,adj.P.Val=.05))
  stopifnot(identical(names(data$models),a$scale),identical(names(grid),b$scale),
     identical(names(mean_fits$models),c$scale))
  # Check all 12 log inputs per region and the full set of fit fields.
  # Reconstruct the assumed ratios in exactly the source's step order.
  compare_fit <- function(model,values,replay,k,tag) {
    ref <- replay$fits[[k]]
    y <- log2(values)
    y[!is.finite(y)] <- NA_real_
    stopifnot(all(ref$design==design),identical(rownames(values),model$region))
    compare_model(paste0(tag,"_",panel,"_",k),model,list(actual=y,reference=ref$x),
       replay$tables[[k]],model[,.(region)])
  }
  for (j in seq_along(data$models)) compare_fit(data$models[[j]],data$inputs[[j]],original,j,"29pm10")
  for (j in seq_along(grid)) {
    x <- data$inputs[[2]]
    x[,7:12] <- x[,7:12]*2^seq(-.40,.60,by=.05)[j]
    compare_fit(grid[[j]],x,original,j+length(data$models),"29pm11")
  }
  for (j in seq_along(mean_fits$models)) {
    compare_fit(mean_fits$models[[j]],mean_fits$inputs[[j]],means,j,"29pm12means")
  }
  compare_fit(mid$model,mid$input,mid_replay,match(panel,panels),"29pm12mid")
}
cat("All 80 model inputs, tests, calls and printed summaries matched\n")
