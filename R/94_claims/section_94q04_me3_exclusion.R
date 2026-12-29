# 94_claims/section_94q04_me3_exclusion.R
# How much does the adult H3K27me3 contrast move without the Cre-positive pair?
# Unit    One numbered pair or one collection date
# Inputs  94q03 shares for four adult pairs, 25f by-date and pair reductions
# Outputs 94_claims/tables/me3/ with each unit and the effect of omitting July 2024
# From research/R run   Rscript 94_claims/section_94q04_me3_exclusion.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/me3"
omit <- "2024-07-25"
shares <- read.delim(file.path(out, "library_shares.tsv")) %>%
  filter(stage == "adult", policy == "readable_unique", start_rule == "as_read")
assays <- read.delim("25_assays/tables/share/unit_effects.tsv") %>%
  filter(assay == "H3K27me3_adult", route == "pairs", dedup == "unique", definition == "historical")

# 94q04.1  Inspect the two affected libraries and the replicated date
# Both exclusion rules remove the same two libraries. Two other pairs
# share a date, so the remaining library weights depend on the chosen unit.
print(select(shares, library, genotype, pair, date, me3_only, quiet))
removed <- filter(shares, date == omit)
stopifnot(setequal(removed$library, c("H3K27me3LateCtrl2", "H3K27me3LateMut2")))
estimate_units <- function(unit) {
  shares %>% group_by(label = .data[[unit]]) %>%
    summarise(date = first(date), controls = sum(genotype == "ctrl"), mutants = sum(genotype == "mut"),
              across(c(me3_only, quiet), ~ mean(log2(.x[genotype == "mut"])) -
                                            mean(log2(.x[genotype == "ctrl"]))),
              .groups = "drop") %>%
    mutate(me3_only_minus_quiet = me3_only - quiet, kept = date != omit)
}
units <- bind_rows(pair = estimate_units("pair"), date = estimate_units("date"), .id = "unit_type")
print(units)
write_precise(units, file.path(out, "adult_units.tsv"))

# 94q04.2  Reproduce the review's six-significant-digit handoff separately
# The published assay table exported the final per-unit contrasts. Keep
# its precision boundary visible before taking the mean of the remaining units.
fields <- c("me3_only", "me3_only_minus_quiet")
reported <- assays %>% transmute(unit_type, label = unit, kept = !startsWith(unit, omit),
          across(all_of(fields), ~ as.numeric(sprintf("%.6g", .x))))
comparisons <- bind_rows(measured = select(units, unit_type, label, kept, all_of(fields)),
                         six_digits = reported, .id = "precision") %>%
  tidyr::pivot_longer(all_of(fields), names_to = "outcome", values_to = "change") %>%
  group_by(precision, unit_type, outcome) %>%
  summarise(n = n(), retained = sum(kept), all_units = mean(change),
            without_July_pair = mean(change[kept]), shift = without_July_pair - all_units,
            .groups = "drop")
print(comparisons)
write_precise(comparisons, file.path(out, "adult_without_July.tsv"))
cat("Saved paired and date-weighted changes in", out, "\n")
