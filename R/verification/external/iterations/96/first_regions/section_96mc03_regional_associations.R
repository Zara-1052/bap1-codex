# 96_matched_centers/section_96mc03_regional_associations.R
# Why do the model drawing and CAC slide give different correlations?
# Unit: an autosomal 25 kb region. Rank and linear correlations estimate
# different quantities and the pilot comparison also separates animals.
# Inputs: 80e and 80f regional values, 85r sex-specific CG and pilot CAC.
# Outputs: tables/regional_correlations.tsv, regional_exclusions.tsv,
# top_CAC_percentile.tsv and tail_means.tsv.
# Working directory: research/R
# Rscript 96_matched_centers/section_96mc03_regional_associations.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "96_matched_centers/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
regional <- "80_discordance/tables/regional.rds"
ordered <- "80_discordance/ordered/regional_chromatin.rds"
sex_changes <- "85_region_review/tables/adult_changes.rds"
pilot <- "85_region_review/tables/pilot_omission.rds"
keys <- c("chrom","start")
response <- c("adult_T","adult_share")
exposures <- c("adult_ub_response","all_CAC_diff","adult_change")

# 1. For the earlier geography comparison, keep one common universe
# regardless of map availability. Use the source precision for the H2A
# ubiquitin change before ranking regions. Average ranks at ties.
original <- as.data.frame(readRDS(regional))
signals <- as.data.frame(readRDS(ordered))
grid <- original %>% filter(valid) %>%
    select(all_of(keys), end, adult_T, adult_share, all_CAC_diff, adult_change) %>%
    left_join(select(signals,all_of(keys),adult_ub_response), by = keys, relationship = "one-to-one")
stopifnot(!anyNA(grid),!anyDuplicated(grid[keys]))
print(head(grid,2))
cat("Adult CAC and total modification, Spearman rho",
    cor(grid$all_CAC_diff,grid$adult_T,method = "spearman"), "\n")
matrix_rows <- function(data, x, y, method, analysis) {
    pairs <- expand.grid(outcome = y, predictor = x, stringsAsFactors = FALSE)
    values <- cor(data[x], data[y], method = method)
    data.frame(analysis, method, pairs, regions = nrow(data),
               correlation = values[cbind(pairs$predictor,pairs$outcome)])
}
geography <- matrix_rows(grid,exposures,response,"spearman","all adult pools")
print(geography)

# 2. The slide uses separate male pilot EM and female evoC measurements.
# Require the two non-CG readouts in both pilots. Retain ineligible rows
# before taking a Pearson correlation against the female outcomes.
by_sex <- as.data.frame(readRDS(sex_changes))
controls <- as.data.frame(readRDS(pilot))
fields <- c("emseq_CC","emseq_CAC","wgbs_CC","wgbs_CAC")
joined <- original %>% filter(valid) %>% select(all_of(keys),end,P13_change) %>%
    left_join(select(by_sex,all_of(keys),F_T,F_share,F_M,F_H), by = keys, relationship = "one-to-one") %>%
    left_join(select(controls,all_of(keys),all_of(fields)), by = keys, relationship = "one-to-one")
removed <- joined[!complete.cases(joined[fields]), ]
measured <- joined[complete.cases(joined[fields]), ]
stopifnot(!anyNA(measured))
print(head(removed))
write_precise(removed, file.path(out,"regional_exclusions.tsv"))
separate <- matrix_rows(measured,c("emseq_CAC","P13_change"),c("F_T","F_share"),
                        "pearson","male pilot or P13 versus female CG")
print(separate)
write_precise(bind_rows(geography, separate), file.path(out,"regional_correlations.tsv"))

# 3. Above the 99th percentile means strictly greater than 99 on the
# average-rank scale. The most extreme regions can depart from a linear
# trend. Each region has one vote in the three reported averages.
rank_pct <- 100*rank(measured$emseq_CAC, ties.method = "average") / nrow(measured)
top <- measured %>% mutate(percentile = rank_pct) %>% filter(percentile > 99)
effects <- top %>% summarise(n = n(), across(c(F_M, F_H, F_T, F_share), mean)) %>%
    mutate(untyped = F_T - F_M - F_H)
print(effects)
write_precise(top, file.path(out,"top_CAC_percentile.tsv"))
write_precise(effects, file.path(out,"tail_means.tsv"))
cat("Saved the two correlation matrices and the exact upper tail in", out, "\n")
