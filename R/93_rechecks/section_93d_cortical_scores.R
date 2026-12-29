# 93_rechecks/section_93d_cortical_scores.R
# Do cortical Nsd1 scores fall further at the dual-mark cerebellar windows?
# Unit    A 500 bp cerebellar window matched to the two cortical tracks
# Inputs  48k merged GSE212845 scores and retained lab CpGs per window
# Outputs 93_rechecks/tables/cortex/ with eligibility rules, changes and genomic intervals
# From research/R run   Rscript 93_rechecks/section_93d_cortical_scores.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
windows <- readRDS("48_nsd/tables/windows.rds")
out <- "93_rechecks/tables/cortex"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
chromosomes <- paste0("chr", 1:19)
stopifnot(!anyDuplicated(windows[c("chrom", "start")]), all(windows$start %% 500 == 0))

# 93d.1  Test three definitions of complete measurement
# The first review required alignment of every lab dyad and a score
# on both strands in both groups. The follow-up checked the shared count
# alone, then each group's paired count separately. Compare their members.
panel <- windows %>%
  select(chrom, start, n, aligned, shared, ncwt_paired, ncko_paired, ncwt_raw, ncko_raw,
         gain11, loss11, flag_both, flag_neither, flag_ac_loss) %>%
  mutate(complete = shared == n & aligned == n, shared_only = shared == n,
         both_paired = ncwt_paired == n & ncko_paired == n,
         change = 100 * (ncko_raw - ncwt_raw))
print(count(panel, gain11, complete, shared_only, both_paired))
stopifnot(all(is.finite(panel$change[panel$complete])))
differences <- filter(panel, complete != shared_only | complete != both_paired)
write_precise(differences, file.path(out, "coverage_changes.tsv"))

# 93d.2  Nominate the comparison groups before checking coverage
# KR combines H3K4me3 and RING1B increases. Ac denotes H3K27ac loss.
# A window meeting both definitions stays in the broader gain group
# but leaves the direct KR minus Ac comparison.
membership <- panel %>% transmute(chrom, start, normal_gain = gain11, normal_loss = loss11,
  gain_KR_only = gain11 & flag_both & !flag_ac_loss,
  gain_Ac_only = gain11 & flag_ac_loss & !flag_both,
  gain_neither = gain11 & flag_neither & !flag_ac_loss,
  gain_both = gain11 & flag_both & flag_ac_loss)
stopifnot(!any(membership$gain_KR_only & membership$gain_Ac_only))
first_dual <- panel[membership$gain_KR_only & panel$complete, ][1, ]
print(first_dual)
cat("The two merged scores differ by", first_dual$change, "points in this window.\n")
write_precise(left_join(panel, membership, by = c("chrom", "start"), relationship = "one-to-one"),
              file.path(out, "window_decisions.tsv.gz"))

# 93d.3  Give each eligible window equal weight
# The deposited 0–1 values are merged, largely binary-coded scores.
# Multiplication by 100 gives score points, with no per-mouse estimate.
measure_group <- function(label, support) {
  candidate <- membership[[label]]
  used <- candidate & panel[[support]]
  selected <- panel[used, ]
  if (!nrow(selected) || anyNA(selected$change)) stop("Incomplete scores in ", label)
  overall <- data.frame(group = label, rule = support, complete = nrow(selected),
    nominated = sum(candidate), control = 100 * mean(selected$ncwt_raw),
    cKO = 100 * mean(selected$ncko_raw), lower = sum(selected$change < 0),
    equal = sum(selected$change == 0), higher = sum(selected$change > 0))
  omitted <- vapply(chromosomes, function(chr) mean(selected$change[selected$chrom != chr]), numeric(1))
  effect <- genomic_interval(mean(selected$change), omitted)
  list(summary = cbind(overall, effect),
       omitted = data.frame(group = label, rule = support, chrom = chromosomes, value = omitted))
}
groups <- c("normal_gain", "normal_loss", "gain_KR_only", "gain_Ac_only", "gain_neither")
rules <- c("complete", "shared_only", "both_paired")
all_groups <- list()
for (rule in rules) for (label in groups)
  all_groups[[paste(rule, label)]] <- measure_group(label, rule)
level <- bind_rows(lapply(all_groups, "[[", "summary"))
omitted <- bind_rows(lapply(all_groups, "[[", "omitted"))
print(filter(level, rule == "complete"))

# 93d.4  Subtract groups within the same chromosome omission
# A difference of endpoints would lose the covariance of the two means.
compare_groups <- function(first, second, support) {
  a <- filter(level, rule == support, group == first)
  b <- filter(level, rule == support, group == second)
  left <- filter(omitted, rule == support, group == first)
  right <- filter(omitted, rule == support, group == second)
  stopifnot(identical(left$chrom, right$chrom), nrow(a) == 1L, nrow(b) == 1L)
  cbind(data.frame(rule = support, first, second, n_first = a$complete, n_second = b$complete),
        genomic_interval(a$estimate - b$estimate, left$value - right$value))
}
contrasts <- bind_rows(lapply(rules, function(rule) bind_rows(
  compare_groups("gain_KR_only", "gain_Ac_only", rule),
  compare_groups("normal_gain", "normal_loss", rule))))
print(contrasts)
write_precise(level, file.path(out, "group_changes.tsv"))
write_precise(omitted, file.path(out, "omissions.tsv"))
write_precise(contrasts, file.path(out, "contrasts.tsv"))
cat("Saved membership and cortical differences in", out, "\n")
