# 94_claims/section_94q42_first_review.R
# What did the first review of the adult report actually recalculate?
# Unit    A dated log2 contrast, class, ranked element set or Hox cluster
# Inputs  22e and 22g dates, 24a–b scales, 26i regional RNA, 28 activity and specificity, 33a PC1
# Outputs 94_claims/tables/first/ with the computations described in the 12:43 inline pass
# From research/R run   Rscript 94_claims/section_94q42_first_review.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/first"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ub <- "22_ubiquitin/tables"
scales <- "24_scale/tables"
maps <- "26_background/tables"
early <- read.delim(file.path(ub,"historical/date_effects.tsv"))
plotted <- read.delim(file.path(scales,"lab_scale_effects.tsv"))
pooled <- read.delim(file.path(scales,"lab_scale_other_marks.tsv"))
paired <- read.delim("94_claims/tables/numbers/offsets_by_date.tsv")
hox <- read.delim("28_specificity/tables/local/hox_by_date.tsv")

# 94q42.1  Average across the four collections after taking within-date logs
# The seven quoted labels include the union of the two quiet classes.
# Never sum their proportions as though all seven were disjoint.
adult <- filter(early, mark == "H2AK119ubLate")
classes <- c("active","ub_other","flank","quiet_inter","quiet_genic","quiet","me3_only")
by_date <- adult %>% select(date, all_of(classes)) %>%
  tidyr::pivot_longer(-date, names_to = "class", values_to = "depth") %>%
  left_join(plotted, by = c("date","class"), relationship = "one-to-one")
stopifnot(nrow(by_date) == 4L * length(classes), all(is.finite(by_date$lab_scale)))
effects <- by_date %>% group_by(class) %>%
  summarise(dates = n(), depth_mean = mean(depth), depth_min = min(depth), depth_max = max(depth),
    negative = sum(depth < 0), positive = sum(depth > 0), lab = mean(lab_scale),
    multiplier = lab / depth_mean, sign_change = sign(lab) != sign(depth_mean), .groups = "drop")
print(effects)
write_precise(by_date, file.path(out, "class_dates.tsv"))
write_precise(effects, file.path(out, "class_summary.tsv"))

# The quiet reference was subtracted within date. Its 95% interval
# uses three degrees of freedom even though there were six library pairs.
dated <- adult %>% transmute(date, me3_only, quiet, difference = me3_only - quiet)
interval <- dated %>% summarise(estimate = mean(difference), n = n(),
    se = sd(difference) / sqrt(n), half = qt(.975, n - 1) * se,
    low = estimate - half, high = estimate + half)
print(dated)
print(interval)
write_precise(dated, file.path(out, "domain_quiet.tsv"))
write_precise(interval, file.path(out, "domain_interval.tsv"))

# 94q42.2  Pooled and collection-paired offsets answer different questions
# The plotted comparison takes a log of group means. The share
# comparison takes means of library logs. Their difference can vary
# by class despite applying just one scale factor per library.
paired_mean <- paired %>% filter(version == "earlier") %>% group_by(mark) %>%
   summarise(paired = mean(log_of_means), low = min(log_of_means), high = max(log_of_means),
             dates = n(), negative_dates = sum(log_of_means < 0), .groups = "drop")
offsets <- pooled %>% transmute(mark, class, n_ctrl, n_mut, lab_scale_pooled, share_scale_pooled,
         class_difference = lab_scale_pooled - share_scale_pooled,
         displayed_difference = round(lab_scale_pooled, 3) - round(share_scale_pooled, 3)) %>%
  left_join(paired_mean, by = "mark", relationship = "many-to-one") %>%
  group_by(mark) %>% mutate(pooled_offset = class_difference[class == "readable"],
    pooling_change = pooled_offset - paired, residual = class_difference - pooled_offset) %>%
  ungroup()
print(filter(offsets, class == "readable"))
write_precise(offsets, file.path(out, "other_offsets.tsv"))

# 94q42.3  Separate activity in CPM from activity per kilobase
# The earlier deciles were ranked by all acetylation controls with
# complementary ubiquitin evaluation dates. Panel D instead ranks on
# one acetylation date at a time. The additional review used pooled
# counts and changed the ranking variable.
strata <- read.delim(file.path(ub,"historical/temporal/level_strata.tsv"))
panel <- read.delim(file.path(ub,"temporal/figure_panelD.tsv"))
review <- read.delim("28_redteam/tables/claim2_decile_effects.tsv")
previous <- strata %>% filter(stratifier == "ctrl_ac_level") %>%
  group_by(q) %>% summarise(ub = mean(ub_eff_heldout), ac = mean(ac_eff), .groups = "drop") %>%
  transmute(version = "all acetylation controls", decile = q+1L, ub, ac)
plotted <- panel %>% transmute(version = "panel D", decile = q+1L, ub, ac)
ranked <- review %>% filter(startsWith(table, "H2AK119ubLate by control ac_")) %>%
  transmute(version = if_else(grepl("density", table), "pooled CPM per kb", "pooled CPM"),
            decile, ub = body_all, ac = NA_real_)
deciles <- bind_rows(previous, plotted, ranked)
stopifnot(!anyDuplicated(deciles[c("version","decile")]), all(table(deciles$version) == 10L))
print(filter(deciles, decile %in% c(1,9,10)))
write_precise(deciles, file.path(out, "activity_deciles.tsv"))

# 94q42.4  The initial map regressions included local peak counts per Mb
# The coefficient named “full” in the earlier table used the regional
# formula. The later fit also included a term for each gene's own peak.
# Excluding those genes changes both the denominator and interpretation.
models <- read.delim(file.path(maps,"rna/clustered_slopes.tsv"))
slopes <- models %>% filter(rule == "reported", map %in% c("genic","inter"),
     model %in% c("region","full","no_local"), term == "ub_map") %>%
  select(map, model, n, estimate, se, lo, hi) %>%
  mutate(own_peak_adjusted = model == "full", own_peak_excluded = model == "no_local")
pc <- read.delim(file.path(maps, "maps/map_pc1.tsv"))
# Two almost equal PC1 changes can switch a tied rank. Repeat the
# original compensated sum in 25 kb bin order. Compare with the
# ordinary mean in 26h before using the two lowest control quintiles.
pc1 <- as.data.frame(readRDS("33_compartments/tables/pc1_bins.rds"))
group_mean <- function(x) {
   keep <- x[!is.na(x)]
   total <- correction <- 0
   for (value in keep) {
     increment <- value - correction
     update <- total + increment
     correction <- (update - total) - increment
     total <- update
   }
   total / length(keep)
}
megabases <- pc1 %>% group_by(chrom, mb = start %/% 1000000) %>%
   summarise(compensated = group_mean(adult_change), .groups = "drop")
ranked_pc <- pc %>% left_join(megabases, by = c("chrom","mb"), relationship = "one-to-one") %>%
   group_by(q) %>% mutate(rank_compensated = rank(compensated), rank_R = rank(adult_change),
           rank_map = rank(ub_map)) %>% ungroup()
stopifnot(!anyNA(ranked_pc$compensated))
print(filter(ranked_pc, rank_compensated != rank_R))
write_precise(ranked_pc,file.path(out,"PC1_ranks.tsv"))
B <- ranked_pc %>% filter(q %in% 0:1) %>% group_by(q) %>%
   summarise(n = n(), rho = cor(rank_map, rank_compensated), ordinary_mean_rho = cor(rank_map, rank_R),
             changed_ranks = sum(rank_compensated != rank_R), .groups = "drop")
gc <- read.delim(file.path(maps,"maps/map_gc_models.tsv")) %>% filter(model == "original")
print(slopes)
print(B)
print(gc)
write_precise(slopes, file.path(out, "map_formulas.tsv"))
write_precise(B, file.path(out, "B_change.tsv"))
write_precise(gc, file.path(out, "sequence_model.tsv"))

# 94q42.5  A local Hox comparison can differ from the reference genome
# Retain each of the four cluster-by-date series. The sign of a small
# excess can vary even when the unadjusted Hox share is always lower.
clusters <- hox %>% filter(region == "me3_peak_bins") %>%
   select(cluster, date, mut_count, ctrl_count, log2_share_ratio, excess_q01, excess_q0, excess_local250)
negative <- clusters %>% group_by(cluster) %>%
  summarise(dates = n(), raw = sum(log2_share_ratio < 0), global = sum(excess_q01 < 0),
            local = sum(excess_local250 < 0), local_min = min(excess_local250),
            local_max = max(excess_local250), .groups = "drop")
print(negative)
write_precise(clusters, file.path(out, "Hox_all_dates.tsv"))
write_precise(negative, file.path(out, "Hox_signs.tsv"))
cat("Saved the early review measurements in", out, "\n")
