# 96_gene_development/section_96gd04_amount_balance.R
# Can the two concentration changes identify a reaction rate?
# Unit: an age difference in the mutant minus control contrast, in points.
# Input: 96gd02 genotype changes and interval versus pooled share estimates.
# Outputs: tables/amount_balance.tsv and ratio_consequences.tsv.
# Working directory: research/R
# Rscript 96_gene_development/section_96gd04_amount_balance.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "96_gene_development/tables"
model <- read.delim(file.path(tables, "genotype_changes.tsv"))
choices <- read.delim(file.path(tables, "ratio_choices.tsv"))

# 1. Apply the identity for classified modification to the measured
# differences. Adding M and H cancels transfer between them. T includes
# a separate modified but untyped category. Keep its contribution visible.
components <- model %>% select(side, mark, term, points) %>%
    tidyr::pivot_wider(names_from = mark, values_from = points) %>%
    mutate(classified = M + H, reconstructed_total = classified + untyped)
stopifnot(max(abs(components$T - components$reconstructed_total)) < 1e-10)
print(filter(components, term == "interaction"))
write_precise(components, file.path(tables, "amount_balance.tsv"))

# 2. In the simplified balance in the discussion, deposition D enters M,
# first oxidation O1 transfers M to H, and further oxidation O2 leaves H.
# Adding an equal contribution to all three processes leaves both measured
# differences unchanged. These coefficients illustrate identifiability.
# No rate is fitted to the groups of different mice.
contributions <- rbind(M = c(D = 1, O1 = -1, O2 = 0), H = c(D = 0, O1 = 1, O2 = -1))
print(contributions)
print(colSums(contributions))
same_displacement <- contributions %*% c(D = 1, O1 = 1, O2 = 1)
stopifnot(all(same_displacement == 0))

# 3. Another possible error is to divide after averaging across positions.
# Within each genotype, contrast this ratio to the mean of interval shares.
averages <- choices %>% group_by(stage, side, condition) %>%
    summarise(average_share = mean(mean_bin_share), pooled_ratio = mean(ratio_of_means),
              difference = pooled_ratio - average_share, .groups = "drop")
print(averages)
write_precise(averages, file.path(tables, "ratio_consequences.tsv"))
cat("Saved contributions to the total and ratio comparison in", tables, "\n")
