# 94_claims/section_94q38_manuscript_denominators.R
# Which population gives a 12% loss and which gives a promoter excess?
# Unit    One DiffBind test, workbook row, or assigned annotation
# Inputs  65c control overlaps and panel counts, 94c17 annotation numbers
# Outputs 94_claims/tables/final/ with three manuscript denominators and conditionals
# From research/R run   Rscript 94_claims/section_94q38_manuscript_denominators.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
versions <- "65_histones/01_runs/tables"
annotations <- "94_chipseeker/tables"
runs <- read.delim(file.path(versions, "v_counts.tsv"))
control <- read.delim(file.path(versions, "heterochromatin.tsv"))
state2 <- read.delim(file.path(versions, "hetero_state.tsv"))
features <- read.delim(file.path(annotations, "workbook_counts.tsv"))
primary <- c("adult_ub_401_v2", "adult_ub_full")

# 94q38.1  Lines 60 and 118 used different descriptions of the denominator
# Anchor the first proportion to *all* regions in each release.
# For an overlap-defined denominator, measure both the fraction of
# regions with a loss and the fraction of losses inside that class.
total <- runs %>% filter(table %in% primary) %>%
  transmute(table, tested = n, losses = down, percent_down = 100 * down / n)
cat("Loss among all regions\n")
print(total)
me3 <- filter(control, table %in% primary)
chromhmm <- filter(state2, table %in% primary)
classes <- bind_rows(
   me3 %>% transmute(table, subtracted, definition = "H3K27me3", n = regions_in_me3, within = down_in_me3),
   me3 %>% transmute(table, subtracted, definition = "H3K27me3 without ac",
                   n = regions_me3_not_ac, within = down_me3_not_ac),
   chromhmm %>% transmute(table, subtracted, definition, n = regions_in_state2, within = down_in_state2)) %>%
  left_join(total, by = "table", relationship = "many-to-one") %>%
  mutate(percent_down_in_class = 100 * within / n, percent_losses_in_class = 100 * within / losses,
         earlier = subtracted == 0,
         width_rule_65c4 = if_else(table == "adult_ub_full", subtracted == 0, subtracted == 1))
# The 65c4 sensitivity preserves the full BED width while taking
# summit windows as one-based inclusive. The earlier verifier read
# both as BED. Keep both possible start interpretations visible.
print(filter(classes, width_rule_65c4) %>% select(table, definition, within, n, percent_down_in_class, percent_losses_in_class))
write_precise(total, file.path(out, "ub_all_tested.tsv"))
write_precise(classes, file.path(out, "ub_heterochromatin.tsv"))

# 94q38.2  Line 144 concerns the balance and number of H3K27me3 calls
# One preliminary P12 contrast used a different partition of samples.
# Keep it visible outside the two analyses of the intended ages.
m3 <- runs %>% filter(grepl("_me3_", table)) %>%
    transmute(table, age = if_else(startsWith(table, "adult"), "adult", "P12"),
       release = case_when(table == "p12_me3_401_may25" ~ "earlier partition",
                          grepl("_401", table) ~ "401 bp", TRUE ~ "full peaks"),
       n, up, down, called = up + down, loss_gain_ratio = down / up, called_percent = 100 * called / n)
m3$loss_gain_ratio[m3$up == 0] <- NA_real_
changes <- m3 %>% filter(release != "earlier partition") %>% group_by(release) %>%
  summarise(change_in_calls = called[age == "adult"] - called[age == "P12"],
            change_in_points = called_percent[age == "adult"] - called_percent[age == "P12"],
            .groups = "drop")
print(m3)
print(changes)
write_precise(m3, file.path(out, "me3_age_tests.tsv"))
write_precise(changes, file.path(out, "me3_age_differences.tsv"))

# 94q38.3  Figure 1D conditions on promoter membership
# Only interval rows on chr1–19 and X enter the annotation comparison.
# Within those rows take the number of ub losses at promoters divided
# by every promoter, then repeat with the complementary class.
ub <- filter(features, label == "adult_H2AK119ub", cls %in% c("down","all"))
loss <- ub %>% group_by(promoter = cat == "Promoter") %>%
   summarise(losses = sum(n[cls == "down"]), tested = sum(n[cls == "all"]),
             percent_down = 100 * losses / tested, .groups = "drop")
print(loss)
write_precise(loss, file.path(out, "1D_loss_at_promoters.tsv"))

# 94q38.4  S6D and 3C instead condition on direction
# Gains and losses have different numbers of tests. “Unchanged” is
# the below-threshold group. It need not have zero mean fold change.
shares <- features %>%
  filter(cls != "all", (label == "adult_ATAC" & cat == "Promoter") |
          (label == "adult_H3K27me3" & cat == "Intron")) %>%
  transmute(panel = if_else(label == "adult_ATAC", "S6D", "3C"),
            label, cat, cls, n, N, percent = 100 * n / N) %>%
  group_by(panel) %>%
  mutate(excess_points = percent - percent[cls == "unchanged"]) %>% ungroup()
print(shares)
write_precise(shares, file.path(out, "S6D_3C_annotations.tsv"))
cat("Saved full-region, class and age comparisons in", out, "\n")
