# 34_regional/section_34l5_exact_pc1_thresholds.R
# What changes when we apply PC1 thresholds to the recorded integer thousandths?
# Unit  one 25 kb bin, then one age-model comparison per DNA endpoint
# Inputs  33a integer decisions, 34f measurements, 34g groups, 34l2 design
# Outputs  34_regional/tables/exact_pc1/{positions,cells,ranks,eligibility,
#          models,gains,errors}.tsv
# Working directory  research/R. Rscript 34_regional/section_34l5_exact_pc1_thresholds.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
folder <- "34_regional/tables"
out <- file.path(folder,"exact_pc1")
dir.create(out, showWarnings = FALSE)
d <- regional_bins(folder)
ticks <- fread("33_compartments/tables/exact_signs.tsv.gz")
key <- c("chrom","start","end")
stopifnot(!anyDuplicated(ticks,by = key))
labels <- ticks[d[, ..key],on = key]
stopifnot(identical(d$flip,labels$original_flip), identical(d$held,labels$original_held))

# 34l5.1  Identify which threshold decisions differ ----------------------
# The sum across three libraries is an integer number of thousandths.
# A sum of zero belongs to neither strict sign. A difference of 600
# between sums is exactly 0.2, so it does not exceed the 0.2 cutoff.
# Keep all continuous measurements and model inputs unchanged.
changes <- cbind(d[, .(chrom,start,end,both,never,P13_ctrl,adult_ctrl,adult_change)],
                 labels[, .(early,adult,original_flip,flip,original_held,held)])
affected <- changes[sign(P13_ctrl) != sign(early) | sign(adult_ctrl) != sign(adult) |
                    original_flip != flip | original_held != held]
print(affected)
write_precise(affected,file.path(out,"positions.tsv"))
grid <- axis_grid(d)
counts <- grid[, .(historical_A = sum(adult_ctrl > 0), exact_A = sum(labels$adult[.I] > 0),
                  historical_marked = sum(both & flip), exact_marked = sum(both & labels$flip[.I])),
               by = .(U_quintile = uq,PC_quintile = pq)]
write_precise(counts[order(U_quintile,PC_quintile)],file.path(out,"cells.tsv"))

# 34l5.2  Recompute the sign-dependent rank comparisons from 34g ----------
# The same continuous values are ranked within each revised population.
new_groups <- list(A = labels$adult > 0, B = labels$adult < 0,
    P13_A_adult_A = labels$early > 0 & labels$adult > 0, P13_B_adult_B = labels$early < 0 & labels$adult < 0)
fields <- c(ub_change,pc_change,k36_change,unname(adult_dna))
ranks <- lapply(names(new_groups),function(name) {
    x <- as.matrix(d[new_groups[[name]], ..fields])
    colnames(x) <- c("U","P","K",dna_marks)
    rho <- cor(x,method = "spearman")
    data.table(cohort = name, spec = "base", predictor = c("U","P","K"), n = nrow(x), as.data.table(rho[1:3, ]))
})
write_precise(rbindlist(ranks),file.path(out,"ranks.tsv"))

# 34l5.3  Which switch analyses need another fit? -------------------------
# Both marked groups and never-marked groups have special roles. Compare
# them separately before refitting the broader non-switch population.
decisions <- function(switch, held) {
    data.table(marked_AB = d$both & switch, unmarked_AB = d$never & switch,
       marked_high = d$both & switch & held, unmarked_high = d$never & switch & held,
       marked_strict = d$both & switch & held & d$ncg >= 100L, non_switch = !switch)
}
old <- decisions(d$flip,d$held)
new <- decisions(labels$flip,labels$held)
comparison <- data.table(cohort = names(old), historical_n = colSums(old), exact_n = colSums(new),
                         reassigned = colSums(old != new))
print(comparison)
write_precise(comparison, file.path(out,"eligibility.tsv"))
# The marked and never-marked selections, including 34n2, are unchanged.
# Stop if a future input changes one and would require another comparison.
stopifnot(all(comparison[cohort != "non_switch",reassigned] == 0L))
design <- readRDS(file.path(folder,"age_design.rds"))
stopifnot(identical(design$cohorts$non_switch, old$non_switch))
refit <- regional_accuracy(d[new$non_switch],age_targets,design$models,design$tests,numerical_order = "release")
write_precise(refit$metrics,file.path(out,"models.tsv"))
write_precise(refit$changes,file.path(out,"gains.tsv"))
write_precise(refit$errors,file.path(out,"errors.tsv"))
cat("Saved exact sign groups and revised non-switch predictions in",out,"\n")
