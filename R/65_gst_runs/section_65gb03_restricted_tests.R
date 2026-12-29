# 65_gst_runs/section_65gb03_restricted_tests.R
# Do fewer tests and the signal of the omitted regions explain the ratio of gains to losses?
# Unit    A February hypothesis and each August peak it intersects.
# Inputs  65gb02 adult_overlap.rds with per-peak p, q, Fold, signal and annotation.
# Outputs 65_gst_runs/tables/ feb_calls_by_aug_status.tsv, feb_concentrations.tsv,
#         restricted_p.rds, feb_bh_in_aug.tsv, bh_by_mapping.tsv, bh_differences.tsv,
#         overlap_coordinate_rules.tsv and coordinate_changes.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gb03_restricted_tests.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/peak_correspondence.R")
overlap <- read_gst("adult_overlap.rds")
feb <- overlap$feb
aug <- overlap$aug
reported <- overlap$pairs

# 1. What was measured in the February windows that did not overlap
# any August region? A single missing hypothesis differs from one
# tested with weaker power. Keep all February windows in this table.
feb$in_aug <- seq_len(nrow(feb)) %in% reported$f
feb$ann <- sub(" \\(.*","",feb$annotation)
regions <- feb %>% filter(call!=0) %>% group_by(call,in_aug) %>%
  summarise(n=n(),median_Conc=median(Conc),median_Conc_ctrl=median(Conc_ctrl),
            median_Conc_mut=median(Conc_mut),median_abs_Fold=median(abs(Fold)),
            median_FDR=median(FDR),pct_promoter=100*mean(startsWith(ann,"Promoter")),
            pct_distal=100*mean(ann=="Distal Intergenic"),.groups="drop") %>%
  mutate(feb_call=ifelse(call>0,"up","down"),tested_in_aug=in_aug) %>%
  dplyr::select(feb_call,tested_in_aug,n:pct_distal)
distribution <- feb %>% group_by(in_aug) %>%
  summarise(n=n(),mean=mean(Conc),sd=sd(Conc),min=min(Conc),q25=quantile(Conc,.25),
            median=median(Conc),q75=quantile(Conc,.75),max=max(Conc),.groups="drop")
print(regions,width=Inf)
print(distribution)
write_precise(regions,file.path(run_tables,"feb_calls_by_aug_status.tsv"))
write_precise(distribution,file.path(run_tables,"feb_concentrations.tsv"))

# 2. The independent reviewer read the exported starts as BED
# coordinates and then padded August by one base on each side.
# Compare both variants to the 1-based closed definition in 65gb02.
direct_f <- feb
direct_a <- aug
direct_f$start0 <- direct_f$start
direct_a$start0 <- direct_a$start
padded_a <- direct_a
padded_a$start0 <- direct_a$start0-1L
padded_a$end <- direct_a$end+1L
matches <- list(closed=reported,direct=adult_pairs(direct_f,direct_a),
                padded=adult_pairs(direct_f,padded_a))
changes <- anti_join(reported,matches$direct,by=c("a","f"))
changes$chrom <- feb$seqnames[changes$f]
print(changes)
write_precise(changes,file.path(run_tables,"coordinate_changes.tsv"))

# Separate the effect of removing February calls from the effect
# of adding August-only calls. Relative enrichment for new losses
# can change the apparent direction ratio even if no call reverses.
observed <- list()
for (test in names(matches)) {
  x <- matches[[test]]
  inside <- seq_len(nrow(feb)) %in% x$f
  tested <- seq_len(nrow(aug)) %in% x$a
  shared <- x$feb_call!=0 & x$aug_call!=0
  for (s in c(1,-1)) {
    f <- feb$call==s
    a <- aug$call==s
    same <- seq_len(nrow(aug)) %in% x$a[x$feb_call==s]
    opposite <- seq_len(nrow(aug)) %in% x$a[x$feb_call== -s]
    observed[[paste(test,s)]] <- data.frame(test,sign=s,inside=sum(inside),feb=sum(f),
       feb_outside=sum(f & !inside),feb_inside=sum(f & inside),fraction_outside=mean(!inside[f]),
       aug=sum(a),aug_untested=sum(a & !tested),aug_same=sum(a & same),aug_opposite=sum(a & opposite),
       aug_tested_without_same=sum(a & tested & !same),aug_no_same=sum(a & !same),
       fraction_no_same=mean(!same[a]),shared_pairs=sum(shared),
       opposite_pairs=sum(x$feb_call*x$aug_call<0))
  }
}
counts <- bind_rows(observed) %>% group_by(test) %>% mutate(
  up_down_inside=feb_inside[sign==1]/feb_inside[sign== -1],
  up_down_outside=feb_outside[sign==1]/feb_outside[sign== -1]) %>% ungroup()
print(counts,width=Inf)
write_precise(counts,file.path(run_tables,"overlap_coordinate_rules.tsv"))

# 3. Each February hypothesis enters the new Benjamini–Hochberg family
# once. The historical implementation also dropped duplicated window
# IDs before attaching the tests back to peaks. Its interval routine
# returned pairs starting inside a February window before the reverse
# direction. Keep all edges separately for the complete region summary.
restricted <- function(x,rule) {
  inside <- seq_len(nrow(feb)) %in% x$f
  q <- rep(NA_real_,nrow(feb))
  stopifnot(!anyNA(feb$p.value[inside]))
  q[inside] <- p.adjust(feb$p.value[inside],method="BH")
  if (rule=="first") {
    x <- x[order(x$feb_start>x$aug_start,x$aug_start),]
    x <- x[!duplicated(x$f),]
  }
  x$restricted_q <- q[x$f]
  x$restricted_call <- ifelse(x$restricted_q<threshold,sign(x$feb_Fold),0L)
  d <- x %>% group_by(aug_id,aug_call) %>% summarise(
     original=any(feb_call!=0),restricted=any(restricted_call!=0),
     same=any(feb_call==aug_call & aug_call!=0),
     same_restricted=any(restricted_call==aug_call & aug_call!=0),.groups="drop")
  totals <- d %>% group_by(aug_call) %>% summarise(n_regions=n(),
    with_feb_call_original_BH=sum(original),with_feb_call_BH_within_Aug_windows=sum(restricted),
    same=sum(same),same_restricted=sum(same_restricted),.groups="drop") %>%
    mutate(aug_region_state=c("Aug down","Aug not called","Aug up")[aug_call+2L],
           n_feb=sum(inside),mapping=rule) %>% dplyr::select(mapping,aug_region_state,n_feb,n_regions:same_restricted)
  list(q=q,links=x,regions=d,totals=totals)
}
first <- restricted(matches$closed,"first")
complete <- restricted(matches$closed,"all")
review <- restricted(matches$direct,"direct")
stopifnot(identical(first$q,complete$q))
summary <- bind_rows(first$totals,complete$totals,review$totals)
print(summary,width=Inf)
affected <- complete$links %>% anti_join(first$links,by=c("a","f"))
print(affected)
write_precise(affected,file.path(run_tables,"bh_differences.tsv"))
write_precise(summary,file.path(run_tables,"bh_by_mapping.tsv"))
write_precise(first$totals %>% dplyr::select(aug_region_state,n_regions:with_feb_call_BH_within_Aug_windows),
              file.path(run_tables,"feb_bh_in_aug.tsv"))
saveRDS(list(feb_id=feb$id,aug_id=aug$id,first=first,complete=complete,review=review),
        file.path(run_tables,"restricted_p.rds"))
cat("Saved both region mappings and the per-hypothesis decisions in",run_tables,"\n")
