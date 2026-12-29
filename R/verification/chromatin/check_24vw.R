# Compare current and earlier scale estimates. The largest signals are
# sums over tens of millions of bins. Use 2e-12 relative on the positive
# totals and 1e-12 absolute on log2 ratios and percentile interpolations.
# Classifications, signs, cohort labels and all printed comparisons are exact.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

keys <- c("set_id","track","layer")
effect_key <- c("set_id","layer","scheme","batch")
signals <- c("p99_lab_rule","p99_2dp","set_p99_min","set_p99_max","set_rel_spread",
             "observed_rnorm_over_base","ratio_p001","ratio_p999","implied_z_ref",
             "T_read","T_nonN","T_auto","T_read_nomask")
estimates <- c("log2_offset","log2_offset_nonN","log2_offset_allauto","log2_offset_nomask","percentile_term")
for (membership in c("own","joint","proxy","combined")) {
  together <- membership=="combined"
  source_dir <- if (together) origin else ref
  suffix <- if (together) ".tsv" else paste0("_",membership,".tsv")
  name <- paste0("p99",suffix)
  x <- read_results(out,name,chars="batch")
  y <- read_results(source_dir,name,chars="batch")
  compare_tables(paste0("24v_p99_",membership),x,y,c(keys,if(together) "membership"),signals,
                 atol=1e-12,rtol=2e-12,thresholds=list(set_rel_spread=.01))
  name <- paste0("offsets",suffix)
  x <- read_results(out,name,chars="batch")
  y <- read_results(source_dir,name,chars="batch")
  compare_tables(paste0("24v_levels_",membership),x,y,c(effect_key,if(together) "membership"),
                 estimates,atol=1e-12,thresholds=setNames(rep(list(0),length(estimates)),estimates))
}
summary <- read_results(out,"summary_by_set.tsv",chars="p99_values")
numeric <- grep("offset_|plotted_minus|leave_one_out",names(summary),value=TRUE)
compare_tables("24w_summary",summary,read_results(ref,"summary_by_set.tsv",chars="p99_values"),
               c("set_id","membership"),numeric,atol=1e-12,thresholds=setNames(rep(list(0),length(numeric)),numeric))
# The printed proxy and average-grid claims use six significant digits
# after the decimal point. Match their recorded precision.
ratios <- read_results(out,"proxy_totals.tsv")
lines <- readLines(file.path(logs,"proxy_totals.log"))
printed <- ratios[,sprintf("%s %s: proxy T=%.6e  mean of %d %s T=%.6e  ratio=%.6f",
                           proxy,condition,proxy_total,n,candidate,mean_total,ratio)]
stopifnot(setequal(printed,grep("^proxy_",lines,value=TRUE)))
print(printed)
chained <- read_results(out,"signatures.tsv")[layer=="base" & frac_on_0p01_grid>.99]
stopifnot(nrow(chained)==8L,all(chained$set_id=="adult_ub"),
          all(vapply(chained$track,function(k) any(grepl(k,lines,fixed=TRUE)),logical(1L))))
# The automatic identity screen is distinct from the reported proxy note.
# Verify the stated candidate ratios against chr19 and direct-copy evidence.
matches <- read_results(out,"proxy_identity.tsv")
expected <- c("H3K27acMut.bw"=.9724,"H2AzCtrl.bw"=1.2474,"H2AzMut.bw"=1.2137,
              "ATACctrl.bw"=.5986,"ATACmut.bw"=.6209,"H3K27me3Mut.bw"=.9832)
for (name in names(expected)) {
  top <- matches[basename(proxy)==name][order(-r)][1L]
  cat(name,basename(top$candidate),top$r,top$ratio_median,"\n")
  stopifnot(round(top$ratio_median,4L)==expected[[name]])
}
# A reported upper bound fails on the full table. Keep that failure
# visible and require the separate annotation correction to identify it.
control <- matches[basename(proxy)=="H3K27me3Ctrl.bw"]
ranked <- read_results(file.path(out,"corrected"),"proxy_rankings.tsv")
stopifnot(sum(control$r>.82)==2L,sum(ranked$above_stated_limit)==2L,
          nrow(ranked)==8L,max(ranked$r)==max(control$r),
          max(ranked[ratio_rank<=2L,r])<=.82,max(control$frac_within_1pct)<.09)
for (file in c("p99.tsv","summary_by_set.tsv")) {
  before <- read_results(out,file)
  after <- read_results(file.path(out,"corrected"),file)
  changed <- which(after$rule_status!=before$rule_status)
  stopifnot(length(changed)==if(file=="p99.tsv") 2L else 1L,
            all(before$set_id[changed]=="proxy_me3"),
            all(grepl(sprintf("%.6f",max(control$r)),after$rule_status[changed],fixed=TRUE)))
  compare_tables(paste0("24w_note_only_",file),before[,!"rule_status"],after[,!"rule_status"],
                 if(file=="p99.tsv") c(keys,"membership") else c("set_id","membership"))
}
cat("Historical r <= 0.82 failed for two candidates. Correct max",max(control$r),"\n")
copies <- read_results(out,"md5_copies.tsv")
stopifnot(nrow(copies[basename(copy_path)=="H2AK119ubCtrl.bw" & basename(path)=="H2AK119ubCtrl4.bw" & identical])>0L,
          nrow(copies[basename(copy_path)=="H2AK119ubMut.bw" & basename(path)=="H2AK119ubMut2.bw" & identical])>0L,
          nrow(copies[basename(copy_path)=="H3K27acCtrl.bw" & basename(path)=="H3K27acCtrl1.bw" & identical])>0L)
cat("All calculated offsets and reported proxy ratios verified\n")

