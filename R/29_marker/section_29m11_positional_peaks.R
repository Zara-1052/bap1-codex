# 29_marker/section_29m11_positional_peaks.R
# Does peak depletion differ at promoter-proximal and interior positions?
# Unit    An H3K27me1 region with at least 1 kb of each type of sequence.
# Inputs  29m09 per-part peak coverage and eligibility, 29m05 chromosome draws.
# Outputs 29_marker/tables/marker_parts_initial_{coverage,groups,support,
#         unsupported,weights} and part_balance.tsv.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m11_positional_peaks.R

library(data.table)
setDTthreads(1L)
source("29_marker/marker_rates.R")
out <- "29_marker/tables"
sites <- fread(file.path(out,"marker_parts_sites.tsv.gz"),na.strings="NA")
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
parts <- c("promoter","terminal","interior")
comparisons <- c("promoter","interior","whole")
rules <- c("raw","position","one_coding")

# 29m11.1  Refit weights on the eligible population ----
# A long promoter also has more chance to intersect a peak. Include
# log promoter and interior lengths and their squares in the contextual
# match. The one_coding model additionally restricts gene assignment.
groups <- sites[,.(total=.N,n=sum(eligible),unique_coding=sum(both_unique),
       promoter=median(as.numeric(promoter_bp)),terminal=median(as.numeric(terminal_bp)),
       interior=median(as.numeric(interior_bp))),by=class][order(class)]
print(groups)
selected <- part_selection(sites,c("gain","other"),"position")
one <- fit_regions(sites,selected,by_part=TRUE)
print(one$balance[feature %in% c("ln_promoter","ln_interior","ln_bp")])
fits <- list()
for (arms in response_pairs) for (rule in rules) {
  choice <- part_selection(sites,arms,rule)
  fits[[length(fits)+1L]] <- fit_regions(sites,choice,by_part=TRUE)
}
adjustment <- balance_tables(fits)
print(adjustment$support[,.(first,other,match,n_first,n_other,ess_first,ess_other)])
write_precise(groups,file.path(out,"marker_parts_initial_groups.tsv"))
write_precise(adjustment$weights,file.path(out,"marker_parts_initial_weights.tsv.gz"))
write_precise(adjustment$support,file.path(out,"marker_parts_initial_support.tsv"))
write_precise(adjustment$unsupported,file.path(out,"marker_parts_initial_unsupported.tsv"))
write_precise(adjustment$balance,file.path(out,"part_balance.tsv"))

# 29m11.2  Ask about the same regions at two positions ----
# A whole-region outcome includes terminal pieces as well. Calculate
# each region's covered fraction before any weighting. A peak spanning
# a boundary can contribute to both positional events.
part_coverage <- function(chosen,assay,gt,area) {
  x <- chosen$x
  fields <- paste(assay,gt,parts,sep="_")
  if (area=="whole") {
    bases <- rowSums(x[,..fields])
    width <- x$gene_bp
  } else {
    bases <- x[[paste(assay,gt,area,sep="_")]]
    width <- x[[paste0(area,"_bp")]]
  }
  stopifnot(all(width>0L),all(bases>=0 & bases<=width))
  hits <- event_rates(data.table(hit=bases>0),chosen$case,chosen$w,x$chrom,draws)
  fractions <- mean_levels(data.table(coverage=bases/width),chosen$case,chosen$w,x$chrom,draws)
  data.table(mark=assay,group=gt,area=area,first_hits=hits$events_first,other_hits=hits$events_other,
    first_rate=hits$rate_first,other_rate=hits$rate_other,rr=hits$ratio,
    rr_lo=hits$ratio_low,rr_hi=hits$ratio_high,rate_change=hits$difference,
    rate_lo=hits$chr_low,rate_hi=hits$chr_high,first_fraction=fractions$first_mean,
    other_fraction=fractions$other_mean,difference=fractions$diff,
    diff_lo=fractions$chr_low,diff_hi=fractions$chr_high)
}
gains <- comparison_rows(sites,one$weights,selected$keys,by_part=TRUE)
print(part_coverage(gains,"ac","mut","promoter"))
print(part_coverage(gains,"ac","mut","interior"))

# 29m11.3  Retain all coverage comparisons and their denominators ----
coverage <- list()
for (i in seq_len(nrow(adjustment$support))) {
  info <- adjustment$support[i,..part_keys]
  pair <- comparison_rows(sites,adjustment$weights,info,by_part=TRUE)
  for (assay in c("adult","ac","ub")) for (gt in c("ctrl","mut")) for (area in comparisons) {
    local <- part_coverage(pair,assay,gt,area)
    coverage[[length(coverage)+1L]] <- cbind(info,local)
  }
}
results <- rbindlist(coverage)
print(results[first=="gain" & other=="other" & match=="position" & group=="mut",
              .(mark,area,first_hits,other_hits,first_rate,other_rate,rr,rr_lo,rr_hi)])
write_precise(results,file.path(out,"marker_parts_initial_coverage.tsv"))
cat("Saved",nrow(results),"positional peak comparisons in",out,"\n")
