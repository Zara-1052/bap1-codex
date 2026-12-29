# Rscript verification/external/check_87t0506.R
# Reconstructed track means against both audit releases. Require the
# original 6-digit display, float32 values exactly, unrounded double
# reductions within 2e-13, and ESS within 1e-9 effective sites.
source("verification/core/compare.R")
source("87_activity_history/history_counts.R")
source("87_activity_history/history_groups.R")
root <- "../reviews/opus_audit/astra_timing"
prior <- file.path(root,"results/tracks")
independent <- file.path(root,"verify/results")
sites <- load_history("audit_sites")
tracks <- load_history("track_means")
samples <- read_tsv(file.path(history_tables,"ac_tracks.tsv"))
tests <- list()
tests$mapping <- compare_tables(samples[setdiff(names(samples),"path")],file.path(prior,"track_libraries.tsv"),"track IDs")
tests$ratios <- compare_tables(file.path(history_tables,"track_ratios.tsv"),
    file.path(independent,"track_library_values.tsv"),"zero and covered",
    numeric_fields=c("RoM_zero","RoM_covered"),atol=2e-13)
means <- sites[,1:5]
for (s in samples$sample) means[[s]] <- as.numeric(sprintf("%.6g",tracks$zero[,s]))
tests$means <- compare_tables(means,file.path(prior,"track_window_means.tsv.gz"),"track cache",
                              numeric_fields=samples$sample,rtol=2e-16)
fi <- which(sites$panel=="frank")
track_sites <- sites[fi,c("chrom","center","label")]
names(track_sites)[3] <- "ac_class"
for (s in samples$sample) {
  track_sites[[paste0(s,"|zero")]] <- tracks$zero[fi,s]
  track_sites[[paste0(s,"|covered")]] <- tracks$covered[fi,s]
}
tests$sites <- compare_tables(track_sites,read_parquet(file.path(independent,"track_sites.parquet")),
           "Frank single and double",numeric_fields=paste0(samples$sample,"|covered"),atol=2e-13)

selection <- load_history("reference_selection")
groups <- load_history("history_groups")
panel <- load_history("sites")
atlas <- which(panel$panel=="lineage")
f <- selection$frank
a <- selection$atlas
prev <- as.data.frame(readRDS("37_nuclear/tables/normal_lineage_groups.rds"))
stopifnot(all(a$source_index==panel$source_index[atlas]))
flags <- with(f,c(all(early==(ac_class=="Early")),all(late==(ac_class=="Late")),all(distal==distal_check),
         sum(early & eligible),sum(late & eligible),sum(any_early & eligible),sum(any_late & eligible),
         mean(a$decile==a$mid_bin)))
for (label in c("Frank","Zhao")) {
  other <- if(label=="Frank") "Zhao" else "Frank"
  old <- prev[prev$reference==label & prev$rule==paste0("given_",other),]
  g <- selection[[label]]$group
  stopifnot(all(a$source_index==old$source_index))
  raw <- history_pair(groups,label,"raw")[atlas,]
  full <- history_pair(groups,label)[atlas,]
  flags <- c(flags,all(old$value==g),sum(g==1),sum(g== -1),
          all((g==1)==(raw[,1]>0)) && all((g== -1)==(raw[,2]>0)),
          all((full>0)==(raw>0)),1/colSums(full^2))
}
ref <- read_tsv(file.path(root,"results/groups/group_checks.tsv"))
ref$value <- as.numeric(ifelse(ref$value=="True","1",ref$value))
tests$groups <- compare_tables(data.frame(check=ref$check,value=flags),ref,"support and effective size",
                                numeric_fields="value",atol=1e-9)
stopifnot(all(flags==ref$value | grepl("_ess_",ref$check)))
save_comparison(do.call(rbind,tests),"verification/external/87t0506.tsv")
