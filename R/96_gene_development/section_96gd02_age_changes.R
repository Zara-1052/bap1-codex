# 96_gene_development/section_96gd02_age_changes.R
# Is the adult 5mCG excess present already at P12? Which chemical forms
# contribute to the change over age in each local acetylation group?
# Unit: a tissue pool at a fixed tail of positions, with equal gene weights.
# Inputs: 96gd01 positions, 38a sample order, 38c interval means.
# Outputs: tables/pool_levels.tsv, by_gene.tsv.gz, mean_levels.tsv,
# age_changes.tsv, genotype_changes.tsv and ratio_choices.tsv.
# Working directory: research/R
# Rscript 96_gene_development/section_96gd02_age_changes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source_tables <- "38_gene_contacts/tables"
out <- "96_gene_development/tables"
positions <- read.delim(file.path(out, "positions.tsv.gz"), stringsAsFactors = FALSE)
library_key <- read.delim(file.path(source_tables, "libraries.tsv"))
grid <- as.data.frame(readRDS(file.path(source_tables, "grid.rds")))
key <- c("gene", "chrom", "start")
marks <- c("M","H","T","F","untyped")
stopifnot(identical(library_key$offset, 0:15), !anyDuplicated(library_key$sample_id))

# 1. M and H average 5mCG and 5hmCG percentages over common CpGs in
# each interval. T also contains modified calls not resolved as M or H.
# The share F is a ratio of the two classified forms at this same interval.
tails <- positions %>% filter(side != "middle") %>%
    select(all_of(key), name, gene_id, side, weight_in_gene)
unmeasured <- anti_join(tails, grid, by = key)
if (nrow(unmeasured)) { print(head(unmeasured)); stop("No DNA row") }
measured <- tails %>% left_join(grid, by = key, relationship = "one-to-one")
by_pool <- function(offset) {
    m <- measured[[paste0("M", offset)]]
    h <- measured[[paste0("H", offset)]]
    t <- measured[[paste0("T", offset)]]
    if (anyNA(m+h+t) || any(m+h <= 0)) stop("Missing numerator or denominator at offset ", offset)
    data.frame(measured[names(tails)], offset, M = m, H = h, T = t,
               F = 100 * h / (m+h), untyped = t - (m+h))
}
first <- by_pool(0L)
print(first %>% filter(name == "Kirrel3", side == "high") %>% select(start, M, H, T, F, untyped) %>% head())

# 2. An interval-rich gene receives the same weight as one with only
# one interval in each tail. Keep the alternative ratio of pooled means
# separate so the reader can see the effect of changing that decision.
pooled <- bind_rows(lapply(library_key$offset, by_pool))
by_gene <- pooled %>% group_by(offset, gene, gene_id, name, side) %>%
    summarise(across(all_of(marks), ~ sum(.x * weight_in_gene)), bins = n(), .groups = "drop")
pool_levels <- by_gene %>% group_by(offset, side) %>%
    summarise(across(all_of(marks), mean), genes = n(), bins = sum(bins), .groups = "drop") %>%
    left_join(library_key, by = "offset", relationship = "many-to-one")
stopifnot(!anyNA(pool_levels), all(table(pool_levels$side, pool_levels$condition, pool_levels$stage) == 4L))
ratios <- pool_levels %>% transmute(sample_id, stage, condition, side, mean_bin_share = F,
           ratio_of_means = 100 * H/(M+H), difference = mean_bin_share-ratio_of_means)
print(head(ratios))
write_precise(by_gene, file.path(out, "by_gene.tsv.gz"))
write_precise(pool_levels, file.path(out, "pool_levels.tsv"))
write_precise(ratios, file.path(out, "ratio_choices.tsv"))

# 3. Cross-sectional change subtracts P12 from the adult average for
# the same genotype. The two ages do not contain the same animals.
long <- pool_levels %>% tidyr::pivot_longer(all_of(marks), names_to = "mark", values_to = "value")
levels_by_group <- long %>% group_by(side, mark, condition, stage) %>%
    summarise(pools = n(), mean_pct = mean(value), .groups = "drop")
age_changes <- levels_by_group %>% tidyr::pivot_wider(names_from = stage, values_from = mean_pct) %>%
    mutate(adult_minus_P12 = adult - P12)
print(filter(age_changes, mark == "M"))
write_precise(levels_by_group, file.path(out, "mean_levels.tsv"))
write_precise(age_changes, file.path(out, "age_changes.tsv"))

# 4. At P12, compare genotypes adjusting for sex. At adult, subtract
# pools in the same sex and batch. The two independent age terms each
# contribute variance to the interaction. Its degrees of freedom follow
# the Welch approximation. These intervals are nominal across outcomes.
fit_change <- function(d) {
    early <- filter(d, stage == "P12") %>% mutate(mutant = as.integer(condition == "mutant"))
    fit <- lm(value ~ sex + mutant, data = early)
    p12 <- unname(coef(fit)["mutant"])
    early_variance <- vcov(fit)["mutant", "mutant"]
    pairs <- d %>% filter(stage == "adult") %>% select(sex, batch, condition, value) %>%
        tidyr::pivot_wider(names_from = condition, values_from = value) %>% mutate(change = mutant - control)
    stopifnot(nrow(pairs) == 4L, all(is.finite(pairs$change)), df.residual(fit) == 5L)
    adult <- mean(pairs$change)
    adult_variance <- var(pairs$change)/nrow(pairs)
    common_variance <- adult_variance + early_variance
    df <- common_variance^2/(adult_variance^2/3 + early_variance^2/5)
    data.frame(term = c("P12", "adult", "interaction"),
               points = c(p12, adult, adult - p12),
               se = sqrt(c(early_variance, adult_variance, common_variance)),
               df = c(5, 3, df)) %>%
        mutate(lo = points - qt(.975, df)*se, hi = points + qt(.975, df)*se)
}
high_methyl <- filter(long, side == "high", mark == "M")
print(fit_change(high_methyl))
effects <- long %>% group_by(side, mark) %>% group_modify(~ fit_change(.x)) %>% ungroup()
print(filter(effects, term == "interaction"))

# 5. Check the direction a second way using age differences. The gain
# of one form and loss of another need not sum to the total exactly.
audit <- age_changes %>% select(side, mark, condition, adult_minus_P12) %>%
    tidyr::pivot_wider(names_from = condition, values_from = adult_minus_P12) %>%
    inner_join(filter(effects, term == "interaction"), by = c("side","mark"), relationship = "one-to-one")
stopifnot(max(abs(audit$mutant - audit$control - audit$points)) < 1e-10)
write_precise(effects, file.path(out, "genotype_changes.tsv"))
cat("Saved library levels and age contrasts in", out, "\n")
