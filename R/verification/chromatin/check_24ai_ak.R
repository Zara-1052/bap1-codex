# Require exact memberships and signs and the original table precision.
# A direct double-precision R coverage read is also compared to the lab's
# unrounded saved coverage means. The table has about 15 decimal digits,
# allow 1e-12 for its repeated float64 run and view sums.
library(data.table)
source("verification/chromatin/compare_printed.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- "24_consumers/tables"
origin <- "../reviews/opus_audit/offset_consumers"
ref <- file.path(origin,"results")
proof <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
read_result <- function(folder,name,chars=character()) {
  table <- fread(file.path(folder,name),na.strings=c("NA",""),integer64="double",
                 colClasses=if (length(chars)) list(character=chars) else NULL)
  for (k in names(table)[vapply(table,is.character,TRUE)])
    set(table,i=which(table[[k]]==""),j=k,value=NA_character_)
  table
}

compare_printed("24ai_gene_response",read_result(out,"q3_section67.tsv"),read_result(ref,"q3_section67.tsv"),
               c("mark","scale"),"%.5g",c("offset_removed","median","wilcoxon_p","reported_median","reported_p"))
precise <- read_result(out,"q3_exact_rescaling.tsv")
print(precise)
stopifnot(all(precise$max_recovery_error<1e-12))
table <- read_result(out,"q3_section67.tsv")[scale=="lab"]
stopifnot(all(abs(precise$original_continuity_p/table$reported_p[match(precise$mark,table$mark)]-1)<1e-10))
compare_printed("24aj_peaks",read_result(out,"q4_section96.tsv"),read_result(ref,"q4_section96.tsv"),
               c("mark","scale"),"%.5g",c("offset","spearman_rho","p","reported_rho","mean_delta","median_log2_ratio"))
compare_printed("24aj_direct",read_result(out,"v4_q4_section96.tsv"),read_result(proof,"v4_q4_section96.tsv"),
               c("mark","scale"),"%.5f",c("factor","mean_delta","spearman_rna"))
compare_printed("24aj_agreement",read_result(out,"v4_q4_agreement.tsv"),read_result(proof,"v4_q4_agreement.tsv"),
               "mark","%.6g",c("max_abs_diff_ctrl","max_abs_diff_mut"))
observations <- read_result(out,"q4_peak_signals.tsv.gz")
coverage <- observations[,.(
      max_ctrl=max(abs(coverage_ctrl-cached_ctrl)),max_mut=max(abs(coverage_mut-cached_mut)),
      peak_count=.N,gene_count=sum(used),changed=sum(sign(delta_lab)!=sign(delta_depth))),by=mark]
print(coverage)
stopifnot(all(coverage$max_ctrl<1e-12),all(coverage$max_mut<1e-12))
fwrite(coverage,"verification/chromatin/fields/24aj_coverage.tsv",sep="\t")
compare_printed("24ak_selection",read_result(out,"q5_geography_ub.tsv"),read_result(ref,"q5_geography_ub.tsv"),
      c("split","scale","threshold"),"%.5g",c("mean_ub_d_KR","mean_ub_d_Ac","unweighted_KR_minus_Ac",
                                             "unweighted_total_adult_KR","unweighted_total_adult_Ac"))
compare_printed("24ak_membership",read_result(out,"v5_q5_membership.tsv"),read_result(proof,"v5_q5_membership.tsv"),
      c("split","group"),"%.4f",c("mean_T_lab","mean_T_added","mean_T_depth",
                                   "lab_ub_d_of_added_min","lab_ub_d_of_added_max"))
compare_printed("24ak_weights",read_result(out,"v5_q5_weighted.tsv"),read_result(proof,"v5_q5_weighted.tsv"),
      c("early","adult","test_sex","arm"),"%.5f",c("T","ub_d_lab","ub_d_depth_same_weights"))
# Independently recover exact IDs from the retained panel and original
# per-library NPY vectors. The 45ae analysis used newly generated signals.
path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
cols <- c("chrom","start","ub_gain","ub_loss","flag_k4","flag_ring","flag_ac_loss","ub_d",
          paste0("gain",c("11","12","21","22")),paste0("total_adult",c("11","12","21","22")))
panel <- read_parquet(file.path(path,"full_panel.parquet"),cols)
sources <- fread("../investigations/acquisition/results/covariate_sources.tsv")[stage=="adult" & mark=="ub"]
near <- vapply(sources$track,function(tag)read_npy(file.path(path,"covariates",paste0(tag,".npy")))[,2L],
                 numeric(nrow(panel)))
delta <- function(totals) {
  scaled <- sweep(near,2L,exp(mean(log(totals)))/totals,"*")
  rowMeans(log2(1+scaled[,sources$condition=="mut"]))-rowMeans(log2(1+scaled[,sources$condition=="ctrl"]))
}
raw <- read_result(ref,"track_totals.tsv")
direct <- read_result(proof,"v1_totals.tsv")
a <- delta(rep(1,ncol(near)))
b <- delta(raw$autosomal_total[match(sources$track,raw$track)])
c <- delta(direct$autosomal_total[match(sources$track,direct$track)])
both <- panel$flag_k4 & panel$flag_ring
expected <- list()
for (split in c("11","12","21","22")) {
  use <- which(panel[[paste0("gain",split)]] %in% TRUE & panel$ub_gain & !panel$ub_loss)
  for (threshold in c(.1,.25)) {
    expected[[paste(split,threshold)]] <- data.table(split=as.integer(split),threshold=threshold,site=use-1L,
       chrom=panel$chrom[use],start=panel$start[use],KR=both[use] & !panel$flag_ac_loss[use],
       Ac=!both[use] & panel$flag_ac_loss[use],lab=a[use],depth=b[use],native=c[use],
       keep_lab=a[use]>=threshold,keep_depth=b[use]>=threshold,keep_native=c[use]>=threshold,
       T=panel[[paste0("total_adult",split)]][use])
  }
}
compare_tables("24ak_all_candidates",read_result(out,"q5_candidates.tsv.gz"),rbindlist(expected),
     c("split","threshold","site"),c("lab","depth","native","T"),atol=1e-12,rtol=1e-14,
     thresholds=list(lab=c(.10,.25),depth=c(.10,.25),native=c(.10,.25)))

