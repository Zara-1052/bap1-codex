# 24_normalization/section_24ns_reliability.R
# Can apparent stability, shallow depth or a different spike convention
# explain why the retrospective factors miss the calibrated result?
# Units are replicate differences, collection dates and ESC submission pairs.
# Inputs are 24nk, 24nn, 24nr and the exact support in 24nv.
# Outputs include duplicate_spread.tsv, depth_stability*, two calibration
# comparison tables, and the same stability checks under exact support.
# Working directory is research/R
# Rscript 24_normalization/section_24ns_reliability.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
root <- peak_result_dir("24_normalization","tables")
verify <- file.path(root,"independent")
for (directory in c(root,file.path(root,"exact"))) {
  scales <- fread(table_file(directory,"library_scales","main"),colClasses=list(character="unit"),
                  na.strings=c("NA",""))[system=="adult"]
  changes <- fread(table_file(directory,"genotype_offsets_by_unit","main"),
                   colClasses=list(character="unit"))[system=="adult"]

  # 24ns.1  Compare two samples of the same genotype on the same date ----
  # The spread is the root mean square pair difference divided by
  # sqrt(2). A genuine date-wide effect would cancel in this contrast.
  spread <- list()
  for (assay in marks) {
    x <- scales[mark==assay]
    for (rule in grep("^M",names(x),value=TRUE)) {
      if (all(is.na(x[[rule]]))) next
      pair <- x[,if (.N==2L) list(delta=diff(get(rule))),by=.(unit,genotype)]
      s <- changes[mark==assay & method==rule,S]
      spread[[paste(assay,rule)]] <- data.table(mark=assay,method=rule,n_duplicate_pairs=nrow(pair),
        sd_duplicate=sqrt(mean(pair$delta^2)/2),max_abs_duplicate_diff=max(abs(pair$delta)),
        mean_S=mean(s),sd_S_across_dates=sd(s))
    }
  }
  duplicate <- rbindlist(spread)
  print(duplicate[method=="M8_bound_IgG1_q0.01"])
  write_precise(duplicate,file.path(directory,"duplicate_spread.tsv"))

  # 24ns.2  Compare the same twelve adult libraries at lower depth ----
  # The draws change coverage and all estimated factors. Average the
  # offset across dates within each seed before comparing seeds.
  by_depth <- changes[mark=="H2AK119ub"]
  by_depth[,`:=`(depth="full",seed=0L)]
  for (s in 1:3) {
    table <- fread(table_file(directory,"genotype_offsets_by_unit",paste0("s",s)),colClasses=list(character="unit"))
    table[,`:=`(depth="1.45M",seed=s)]
    by_depth <- rbind(by_depth,table)
  }
  per_seed <- by_depth[,.(average=mean(S),sd=sd(S)),by=.(method,depth,seed)]
  stability <- per_seed[,.(mean_S=mean(average),seed_range=diff(range(average)),date_sd=mean(sd)),
                         by=.(method,depth)]
  wide <- dcast(stability,method~depth,value.var=c("mean_S","seed_range","date_sd"))
  wide[,shift_at_low_depth:=mean_S_1.45M-mean_S_full]
  print(wide[method %in% c("M2b_lab_rule_fragments","M7_csif","M5_median_ratio_bins10k")])
  write_precise(by_depth,file.path(directory,"depth_stability_by_unit.tsv"))
  write_precise(wide,file.path(directory,"depth_stability_summary.tsv"))
}

# 24ns.3  Score methods against both submitted fly calibrations ----
# The independent script described a comparison at three resolutions
# but included only its 1 kb fit. Preserve that table, then add the
# larger blocks and their two possible support rules to a separate file.
benchmark <- fread(file.path(verify,"esc_recomputed.tsv"))
turns <- fread(file.path(verify,"csif_verify.tsv"))[startsWith(set,"esc_")]
resolutions <- fread(file.path(root,"csif_binsize_offsets.tsv"))[system=="esc" & bin>1000]
alternate <- fread(file.path(verify,"csif_bins_verify.tsv"))
score <- function(mark_id,method_id,definition,offsets) {
  given <- benchmark[mark==mark_id & method=="truth_rx_with_input"]
  fly <- benchmark[mark==mark_id & method=="truth_fly_only"]
  stopifnot(nrow(given)==1L,nrow(fly)==1L)
  data.table(mark=mark_id,method=method_id,source=definition,
    pair1=offsets[1L],pair2=offsets[2L],
    err_rx_p1=offsets[1L]-given$pair1,err_rx_p2=offsets[2L]-given$pair2,
    err_fly_p1=offsets[1L]-fly$pair1,err_fly_p2=offsets[2L]-fly$pair2)
}
rows <- extended <- labels <- list()
for (assay in unique(benchmark$mark)) {
  d <- benchmark[mark==assay]
  for (k in d[!startsWith(method,"truth"),method]) {
    effects <- as.numeric(d[method==k,.(pair1,pair2)])
    rows[[paste(assay,k)]] <- score(assay,k,"verify",effects)
  }
  z <- turns[set==paste0("esc_",assay)][order(unit)]
  rows[[paste(assay,"csif")]] <- score(assay,"M7_csif_1kb","verify",z$S)
  for (size in c(5L,10L)) {
    method <- paste0("M7_csif_",size,"kb")
    old <- resolutions[mark==assay & bin==size*1000L][order(unit)]
    new <- alternate[mark==assay & bin_kb==size][order(unit)]
    extended[[paste(assay,size,"a")]] <- score(assay,method,"unit",old$S)
    extended[[paste(assay,size,"b")]] <- score(assay,method,"verify",new$S)
  }
  lab <- d[method=="truth_rx_with_input"]
  raw <- d[method=="truth_fly_only"]
  labels[[assay]] <- data.table(mark=assay,method="TRUTH rx with input / fly-only",source="verify",
      pair1=sprintf("%.3f / %.3f",lab$pair1,raw$pair1),pair2=sprintf("%.3f / %.3f",lab$pair2,raw$pair2))
}
table <- rbindlist(rows)
extended <- rbindlist(extended)
print(extended[mark=="H2AK119ub"])
write_precise(rbindlist(list(rbindlist(labels),table),fill=TRUE),file.path(verify,"esc_two_truths.tsv"))
write_precise(rbind(table,extended),file.path(verify,"esc_all_resolutions.tsv"))
cat("Saved depth and reference comparisons in",root,"\n")

