# From research/R in mariner_env run   Rscript verification/rna/check_60h2.R
# Compare 52e and 60g at the dyad within the same physical peak before
# checking the six independently printed comparisons. No intervals are
# compared because the earlier chapter omitted chromosomes, 60h uses pairs.
suppressPackageStartupMessages(library(dplyr))
source("60_composition/panel_weights.R")
out <- "60_composition/tables"
audit <- "verification/rna"
grid <- readRDS(file.path(out,"atlas_grid.rds"))
reference <- grid$reference[!is.na(grid$slot)]
available <- readRDS(file.path(out,"late_export_available.rds"))
sets <- readRDS(file.path(out,"target_windows.rds"))$assays
loci <- readRDS("51_dyads/tables/panels.rds")
support <- read.delim(file.path(out,"atlas_grid.tsv"))
autosomes <- support$chrom

# In 52e, a,b enclose the entire window and i,j mark the subtracted
# region of a flank. Both are prefix indices into chromosome-specific
# intersection sites. In 60g the CpG has a whole-genome slot.
slots_in_peak <- function(x,slots,window) {
  if (window == "core") return(slots[sequence(x$b-x$a,x$a+1L)])
  low <- sequence(x$i-x$a,x$a+1L)
  high <- sequence(x$b-x$j,x$j+1L)
  slots[c(low,high)]
}
checked <- list()
for (index in seq_len(nrow(support))) {
  chromosome <- support$chrom[index]
  direct <- readRDS(file.path("52_neighbors/exact",paste0(chromosome,".rds")))
  last <- sum(support$all_sites[seq_len(index)])
  on_chr <- seq.int(last-support$all_sites[index]+1L,last)
  positions <- grid$slot[on_chr]
  common <- !is.na(positions) & available[positions]
  stopifnot(all(common == direct$masks$intersection))
  slots <- positions[common]
  for (group in c("atac_gain","atac_loss","atac_other")) {
    a <- filter(sets[[group]],chrom == chromosome)
    b <- filter(loci[[group]],chrom == chromosome)
    stopifnot(all(a$center == b$center),identical(a$direction,b$direction),
              !anyDuplicated(b$id),nrow(a) == nrow(b))
    sites <- lapply(focal_positions(reference,a),restrict_positions,available = available)
    retain <- sites$core$n > 0 & sites$flank$n > 0
    for (window_type in names(sites)) {
      d <- filter(direct$regions$intersection,panel == group,window == window_type)
      target <- sites[[window_type]]
      stopifnot(identical(d$id,b$id),identical(d$keep,retain),all(d$n == target$n))
      projected <- slots_in_peak(d,slots,window_type)
      if (!identical(as.integer(target$slot),as.integer(projected))) {
        mismatch <- which(target$slot != projected)[1]
        stop(chromosome," ",group," ",window_type," slot ",mismatch,
             ", projected ",projected[mismatch]," and observed ",target$slot[mismatch])
      }
      checked[[length(checked)+1L]] <- data.frame(chrom = chromosome,group,window_type,
        eligible = sum(retain),excluded = sum(!retain),occurrences = sum(target$n[retain]),
        all_occurrences = length(projected),slot_mismatch = 0L)
    }
  }
}
sites <- bind_rows(checked)
print(group_by(sites,group,window_type) %>% summarise(across(eligible:slot_mismatch,sum),.groups = "drop"))
readr::write_tsv(sites,file.path(audit,"60h2_sites.tsv"))

# Binary32 percentages in 60f have at most 2^-18 pp rounding error below
# 100. Allow 4e-6 pp per pool and twice that per difference for residual
# summation error. Printed history requires exact ten-digit strings after
# numeric conversion, and 1e-12 pp on the double-precision weighted mean.
samples <- read.delim(file.path(out,"atac_target_pools.tsv"))
actual <- read.delim(file.path(out,"atac_target_differences.tsv"))
log <- read.table("../logs/mixture_confirm.log",col.names = c("panel","earlier","weighted","gap"))
comparison <- inner_join(actual,log,by = "panel",relationship = "one-to-one") %>%
  mutate(earlier_error = printed_pp-earlier,weighted_error = weighted_pp-weighted,
         gap_error = printed_gap_pp-gap) %>%
  left_join(group_by(samples,panel) %>% summarise(n = n_distinct(sample_id),
            max_pool_gap = max(abs(gap_pp)),.groups = "drop"),by = "panel",relationship = "one-to-one")
readr::write_tsv(comparison,file.path(audit,"60h2.tsv"))
print(comparison[c("panel","earlier_error","weighted_error","gap_error","max_pool_gap")])
stopifnot(nrow(sites) == 114L,nrow(comparison) == 6L,nrow(log) == 6L,all(comparison$n == 8L),
          nrow(samples) == 48L,all(comparison$earlier_error == 0),
          all(abs(comparison$weighted_error) <= 1e-12),all(abs(comparison$gap_error) <= 1e-12),
          all(comparison$max_pool_gap < 4e-6),all(abs(comparison$full_gap_pp) < 8e-6),
          !any(comparison$sign_changed))
cat("Verified",sum(sites$occurrences),"peak-dyad memberships and six printed comparisons.\n")
