# From research/R   Rscript verification/rna/check_65p19.R
# Repeat all independent verifier display strings and test the extra
# log-only calculations separately from the historical report's claims.
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/meth_panel_checks.R")
original <- read4("verify_key_numbers.tsv",second5)
output <- list()
record <- function(check,value,note=NA_character_) {
  output[[check]] <<- data.frame(check,value=as.character(value),note)
}
directions <- read5("gene_directions")
for (j in 1:2) {
  d <- directions[j,]
  label <- d$mark
  record(paste(label,"genes tested (dedup)"),d$n_tested)
  record(paste(label,"n significant"),d$n_sig)
  record(paste(label,"sig increased"),sprintf("%d/%d = %.2f%%",d$sig_n_increased,d$n_sig,d[["sig_pct_increased (03b)"]]))
  record(paste(label,"all >0"),sprintf("%d/%d = %.2f%%",d$all_n_positive,d$n_tested,d$all_pct_positive))
  record(paste(label,"mean pp sig / all"),sprintf("%+.3f / %+.3f",d[["sig_mean_pp (07 subtitle)"]],d$all_mean_pp))
  record(paste(label,"median pp sig / all"),sprintf("%+.3f / %+.3f",d$sig_median_pp,d$all_median_pp))
  record(paste(label,"mean pp non-sig"),sprintf("%+.3f (pct>0 %.1f%%)",d$nonsig_mean_pp,d$nonsig_pct_positive))
}
quad <- read5("gene_quadrants")
q4 <- function(i) sprintf("%d/%d = %.2f%%",quad[["n_Q4 mC up/hmC down"]][i],quad$n[i],
                         quad[["pct_Q4 mC up/hmC down"]][i])
record("section05 co-significant (symbol join)",paste(q4(5),"Q4"))
for(i in 1:2) {
  key <- c("co-significant intervals","all tested intervals")[i]
  record(paste("quadrant Q4",key),q4(i),sprintf("expected if independent %.1f%%, rho %.3f",
                         quad$pct_Q4_expected_if_signs_independent[i],quad$rho_spearman[i]))
}
ranges <- read5("pool_pair_ranges")
for(i in 1:3) {
  r <- ranges[i,]
  record(paste("pool-pair rho,",r$kind),sprintf("n_contrasts=%d range [%.3f, %.3f] median %.3f",
            r$n_contrasts,r$minimum,r$maximum,r$median))
}
starts <- read5("tss_overlap")
x <- subset(starts,query=="gene_mc laboratory")
record("gene bodies with TSS distance 0",sprintf("%d/%d",x$no_gap,x$n),sprintf("<=2kb: %d",x$within_2kb))
x <- subset(starts,query=="prom_mc tested BED")
record("promoter records unique intervals",x$n,sprintf("<=2kb from tx TSS: %d",x$within_2kb))
peak <- read5("reporting_peaks")
total <- subset(peak,group=="all")
record("GST peaks tested",total$n,sprintf("{'NS': %d, 'Up': %d, 'Down': %d}",total$below,total$up,total$down))
compare <- read5("peak_comparators")
for (i in c(1,3)) {
  key <- if(i==1L) "pc_broad" else "k27me3"
  x <- compare[i,]
  record(paste("GST Down vs NS,",key),
    sprintf("%d/%d (%.1f%%) vs %d/%d (%.1f%%) OR %.3f",x$marked_loss,x$losses,x$marked_loss/x$losses*100,
       x$marked_control,total$below,100*x$marked_control/total$below,x$OR),
    sprintf("Down share among flagged %.2f%%",x$pct_down_in_comparison))
  x <- compare[i+1,]
  record(paste("GST Down vs Up,",key),sprintf("%d/%d vs %d/%d OR %.2f",
    x$marked_loss,x$losses,x$marked_control,total$up,x$OR),
    sprintf("Down share among significant flagged %.1f%%",x$pct_down_in_comparison))
}
record("GST Down peaks outside Polycomb-like states",sprintf("%d/%d",compare$other_loss[1],total$down))
loss <- subset(read5("peak_state_rates"),chromatin_state!="ALL")
loss <- loss[order(-loss$n_down),]
record("GST Down per state",paste0("{",paste(sprintf("'%s': %d",loss$chromatin_state,loss$n_down),collapse=", "),"}"))
models <- read5("spline_attempts")
record("logit OR Down vs NS, pc_broad, unadjusted / Conc spline df6",
       sprintf("%.3f / %.3f",models$OR[1],models$OR[2]),
       sprintf("95%% CI adj [%.3f, %.3f] (peaks as units)",models$low[2],models$high[2]))
record("median Conc pc_broad / Unmarked",sprintf("%.3f / %.3f",peak$median_conc[peak$group=="broad"],
                       peak$median_conc[peak$group=="unmarked"]))
shift <- subset(compare,label=="shifted_query" & comparator=="NS")
record("GST Down vs NS pc_broad, start+1 convention",sprintf("%d/%d vs %d/%d OR %.3f",
       shift$marked_loss,shift$losses,shift$marked_control,total$below,shift$OR))
gst <- read_panel_file("gst_states.rds")
old <- read4("gst_peaks_states.tsv.gz",issued5)
record("agreement with auditor's GST peak states (row order)",sprintf("%.3f%%",
       100*mean(gst$chromatin_state==old$chromatin_state)))
checks <- list(text=compare_sheet(bind_rows(output),original,"Independent key numbers","check"))
# The two reruns saved gene and promoter labels. Compare all console
# lines without the startup command and end timestamp.
console <- lapply(c("verify.log","verify_rerun.log","verify_rerun2.log"),function(file) {
  x <- readLines(file.path(source5,"verify/logs",file))
  data.frame(line=x[-c(1,length(x))])
})
for (i in 2:3) checks[[paste0("rerun",i)]] <- compare_sheet(console[[i]],console[[1]],paste("Verifier console",i))
finish5(checks,"19")
