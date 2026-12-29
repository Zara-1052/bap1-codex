# 65_histones/05_placement/section_65x2_expected_pairs.R
# How often does the sign of excess overlap depend on the placement space?
# Unit    An oriented pair of peak sets under the same support criterion.
# Inputs  65w4 legal and historical expected counts. For historical comparison
#         only, 65w5 reconstructed nulls and 31i one-hit expectations.
# Outputs 65_histones/05_placement/tables/{pair_expectations,reversals,
#         sampler,bp_odds}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65x2_expected_pairs.R

source("shared/precision.R")
folder <- "65_histones/05_placement"
out <- file.path(folder,"tables")
historical <- read.delim(file.path(folder,"history/statistics.tsv"))
inputs <- c("S1G_candidate_fullpeak","H2AZ_fullpeak","H2AZ_summit")
analytic <- do.call(rbind,lapply(inputs,function(name)
  read.delim(file.path(out,paste0(name,"_pairs.tsv")))))
one_hit <- read.delim("31_panels/tables/geometry/crosswise_fullpeak.tsv")
data.table::setDTthreads(1L)
key <- function(x) paste(x$study,x$geometry,x$query,x$target)

# 1. Verify common row counts, then compare expectations for the
# same supported query widths. The reported means and SDs were rounded
# to three decimals. Use the same precision for Monte Carlo diagnostics.
stopifnot(!anyDuplicated(key(historical)),!anyDuplicated(key(analytic)))
h <- historical[match(key(analytic),key(historical)),]
stopifnot(!anyNA(h$query),all(analytic$archived_n==h$n_query),
          all(analytic$archived_hits==h$observed))
analytic$archived_mean <- round(h$null_mean,3)
analytic$archived_sd <- round(h$null_sd,3)
analytic$archived_z <- round(h$z,3)
analytic$archived_log2OR <- h$log2OR
analytic$error_in_SE <- with(analytic,(duplicate_prefix_mean-archived_mean)/pmax(.0005,archived_sd/100))
analytic$lost_support <- analytic$archived_n-analytic$n
analytic$delta_pairs <- analytic$pairs-analytic$legal_expected
print(subset(analytic,study=="S1G_candidate" & query %in% c("Dev_dn","GenoLate_dn") &
         target %in% c("Dev_dn","GenoLate_dn") & query!=target,
         c(query,target,n,pairs,prefix_expected,legal_expected,reverses)))
write_precise(analytic,file.path(out,"pair_expectations.tsv"))

# 2. The descriptive floor of ten refers to all three counts, not
# the number of sites. It excludes most H2A.Z summit cells.
cross <- subset(analytic,different_group)
rates <- function(x,population) {
  y <- aggregate(cbind(comparisons=rep(1L,nrow(x)),reversed=as.integer(reverses))~
                 study+geometry,x,sum)
  data.frame(y,population,frac=y$reversed/y$comparisons)
}
summary <- rbind(rates(cross,"all"),rates(subset(cross,informative),"all counts >= 10"))
print(summary)
write_precise(summary,file.path(out,"reversals.tsv"))

# 3. The earlier histone review included the 64 adult one-hit cells
# and the 36 S1G pair-count cells. Its colours summarize clipped base
# coverage and its stars describe a different, historical statistic.
original <- subset(historical,study!="H2AZ")
adult <- original$study=="adult"
prefix <- numeric(nrow(original))
match_one <- function(x) paste(x$query,x$target)
prefix[adult] <- one_hit$prefix_mean[match(match_one(original[adult,]),match_one(one_hit))]
prefix[!adult] <- analytic$duplicate_prefix_mean[match(key(original[!adult,]),key(analytic))]
stopifnot(!anyNA(prefix))
sampler <- data.frame(run=ifelse(adult,"adult","development"),
    original[c("query","target","n_query","query_hits_own_space","any_hit","pair_hits")],
    archive_hits=original$observed,archive_mean=round(original$null_mean,3),
    archive_sd=round(original$null_sd,3),archive_z=round(original$z,3),
    prefix_mean=prefix,archive_log2OR=original$log2OR,archive_padj=original$padj)
sampler$delta_in_MC_SE <- with(sampler,(prefix_mean-archive_mean)/(archive_sd/100))
bp <- data.frame(run=sampler$run,original[c("query","target","background_bp",
      "query_bp_before","query_bp_after","target_bp_before","target_bp_after",
      "overlap_bp","log2OR")],z=sampler$archive_z)
bp$opposing_sign <- sign(bp$z)!=sign(bp$log2OR)
other <- sub("_.*","",bp$query)!=sub("_.*","",bp$target)
print(with(bp[other,],table(run,opposing_sign)))
write_precise(sampler,file.path(out,"sampler.tsv"))
write_precise(bp,file.path(out,"bp_odds.tsv"))
cat("Saved",nrow(analytic),"pair comparisons and",nrow(sampler),"historical checks in",out,"\n")
