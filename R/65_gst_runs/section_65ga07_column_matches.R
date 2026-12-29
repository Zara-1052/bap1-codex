# 65_gst_runs/section_65ga07_column_matches.R
# Which BAM fits each count column, and which libraries best explain February?
# Unit    An exported count column against one of the 30 candidate libraries.
# Inputs  65ga01–06 labels, recovered counts, sampled BAM observations and lab reports.
# Outputs 65_gst_runs/tables/ identity_columns.tsv, column_candidates.tsv,
#         feb_candidates.tsv, feb_predictions.rds, concentration_checks.tsv,
#         scale_products.tsv, scale_summary.tsv and s48_candidates.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_runs/section_65ga07_column_matches.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
rc <- read_gst("sampled_counts.rds")
lib <- read_gst("library_size.tsv")
hypotheses <- read_gst("export_columns.tsv")
flags <- read_gst("bam_flags.tsv")
lib <- lib[match(colnames(rc$counts),basename(lib$bam)),]
stopifnot(!anyNA(lib$track))
minimum <- 10L

# 1. A normalization multiplier changes the median log ratio, but
# should introduce little *spread* across peaks. Test each BAM on
# the same sampled regions before applying the raw-count threshold.
column_scores <- function(y,x) {
  ok <- x>=minimum & y>0
  r <- log2(y[ok]/x[ok])
  c(n=sum(ok),sd_log2=sd(r),factor=median(2^r))
}
matches <- alternatives <- list()
for (version in c("aug","agectrl","agemut")) {
  counts <- read_normalized(version)
  use <- rc$region$table==version
  join <- match(peak_key(rc$region[use,]),peak_key(counts))
  stopifnot(!anyNA(join),!anyDuplicated(join))
  raw <- rc$counts[use,]
  for (column in names(counts)[-(1:5)]) {
    y <- counts[[column]][join]
    values <- t(vapply(seq_len(nrow(lib)),function(i) column_scores(y,raw[,i]),numeric(3)))
    ranking <- order(values[,"sd_log2"],method="radix")
    best <- ranking[1]
    second <- ranking[2]
    name <- paste(version,column)
    alternatives[[name]] <- data.frame(table=version,column,bam=lib$short,values,
              rank=match(seq_len(nrow(lib)),ranking),row.names=NULL)
    matches[[name]] <- data.frame(table=version,column,best_bam=lib$short[best],
       sd_log2_best=values[best,"sd_log2"],second_bam=lib$short[second],
       sd_log2_second=values[second,"sd_log2"],factor_norm_over_raw=values[best,"factor"],
       bam_mapped_reads=lib$bam_mapped[best])
  }
}
all_scores <- bind_rows(alternatives)
identity <- bind_rows(matches) %>% mutate(factor_x_libsize=factor_norm_over_raw*bam_mapped_reads)
print(filter(all_scores,column=="S48mut1",rank<=3) %>% arrange(rank))
print(filter(identity,grepl("adult_.*6$|S48|P90_mut1",column)))
stopifnot(identical(identity$column,hypotheses$column),identical(identity$table,hypotheses$table))
disagreement <- identity$best_bam!=hypotheses$bam
if (any(disagreement)) {
  print(cbind(identity[disagreement,],hypotheses[disagreement,"bam",drop=FALSE]))
  stop("Name prediction disagrees with observed counts")
}
write_precise(all_scores,file.path(run_tables,"column_candidates.tsv"))
write_precise(identity,file.path(run_tables,"identity_columns.tsv"))

# 2. Does a size factor undo mapped-end depth or MAPQ-filtered depth?
# The earlier audit used the sample SD over all columns. A separate
# check used population SD after dropping S48. Preserve both.
products <- hypotheses %>% select(table,column,track,libsize,diffbind_factor) %>%
  left_join(select(lib,track,diffbind_libsize),by="track",relationship="many-to-one") %>%
  mutate(mapped=libsize*diffbind_factor,full_q15=diffbind_libsize*diffbind_factor,
         s48=column %in% c("S48mut1","P90_mut1"),observed=identity$factor_x_libsize)
sizes <- products %>% group_by(table) %>%
    summarise(observed_mean=mean(observed),observed_cv=sd(observed)/mean(observed),
      mapped_mean_depth=mean(libsize),full_mean=mean(full_q15),full_cv=sd(full_q15)/mean(full_q15),
      others_mean=mean(mapped[!s48]),others_cv=sqrt(mean((mapped[!s48]-others_mean)^2))/others_mean,
      others_min=min(mapped[!s48]),others_max=max(mapped[!s48]),.groups="drop")
s48 <- flags[grepl("_S48_",flags$bam),]
candidates <- c(mapped=s48$mapped,proper=s48$proper,all_records=s48$records)
diagnostics <- bind_rows(lapply(c("aug","agemut"),function(t) {
  value <- products$diffbind_factor[products$table==t & products$s48]*candidates
  data.frame(table=t,candidate=names(candidates),n=candidates,product=value,
    percent_difference=100*(value/sizes$others_mean[sizes$table==t]-1))
}))
print(sizes,width=Inf)
print(diagnostics)
write_precise(products,file.path(run_tables,"scale_products.tsv"))
write_precise(sizes,file.path(run_tables,"scale_summary.tsv"))
write_precise(diagnostics,file.path(run_tables,"s48_candidates.tsv"))

# 3. Contrast log after averaging with the mean of logged values.
aug <- read_results("aug")
norm <- read_normalized("aug")
j <- match(peak_key(aug),peak_key(norm))
stopifnot(!anyNA(j),!anyDuplicated(j))
concentration <- bind_rows(lapply(c("ctrl","mut"),function(gt) {
  d <- as.matrix(norm[j,grepl(gt,names(norm))])
  issued <- aug[[paste0("Conc_",gt)]]
  data.frame(genotype=gt,method=c("log2(mean)","log2(mean+1)","mean(log2(x+1))"),
     max_abs=c(max(abs(log2(rowMeans(d))-issued)),max(abs(log2(rowMeans(d)+1)-issued)),
               max(abs(rowMeans(log2(d+1))-issued))))
}))
print(concentration)
write_precise(concentration,file.path(run_tables,"concentration_checks.tsv"))

# 4. February did not report per-library counts. Compare five plausible
# sets on sampled peaks with at least 20 raw observations. Here the
# denominator is the earlier index-based approximation to full depth.
feb <- read_results("feb",c(key,"Conc","Conc_ctrl","Conc_mut","Fold"))
use <- rc$region$table=="feb"
obs <- feb[match(peak_key(rc$region[use,]),peak_key(feb)),]
stopifnot(!anyNA(obs$Fold))
sets <- list("all14 (250724 P90 2v2 + 250917 5v5)"=c(250724,250917),
   "250917 5v5 only"=250917,"250724 P90 2v2 only"=250724,
   "250917 + 260404 adult (6v6)"=c(250917,260404),
   "all adult 8v8 (250724+250917+260404 adult)"=c(250724,250917,260404))
reports <- predictions <- list()
for (name in names(sets)) {
  eligible <- lib$stage=="adult" & lib$batch %in% sets[[name]]
  ctrl <- which(eligible & lib$genotype=="ctrl")
  mut <- which(eligible & lib$genotype=="mut")
  idx <- c(ctrl,mut)
  counts <- rc$counts[use,idx]
  depth <- lib$bam_mapped[idx]
  normalized <- sweep(counts,2,mean(depth)/depth,"*")
  keep <- rowSums(counts)>=20L
  group <- lib$genotype[idx]
  delta <- log2(rowMeans(normalized[,group=="mut"]))-log2(rowMeans(normalized[,group=="ctrl"]))
  total <- log2(rowMeans(normalized))
  measured <- obs$Conc_mut-obs$Conc_ctrl
  error <- delta[keep]-measured[keep]
  predictions[[name]] <- data.frame(keep,delta,measured,total,issued=obs$Conc)
  reports[[name]] <- data.frame(candidate=name,n_ctrl=length(ctrl),n_mut=length(mut),
    n_regions=sum(keep),r_diff=cor(delta[keep],measured[keep]),mae_diff=mean(abs(error)),
    median_err_diff=median(error),r_conc=cor(total[keep],obs$Conc[keep]),
    median_err_conc=median(total[keep]-obs$Conc[keep]),r_fold=cor(delta[keep],obs$Fold[keep]))
}
feb_candidates <- bind_rows(reports)
print(feb_candidates)
write_precise(feb_candidates,file.path(run_tables,"feb_candidates.tsv"))
saveRDS(list(intervals=obs,candidates=predictions),file.path(run_tables,"feb_predictions.rds"))
cat("Saved",nrow(all_scores),"individual comparisons and five February predictions in",run_tables,"\n")
