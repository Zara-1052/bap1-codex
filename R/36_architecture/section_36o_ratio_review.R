# 36_architecture/section_36o_ratio_review.R
# Can a reader recover the developmental contrast from the two arm means?
# Unit  one library-level difference across the primary region pairs
# Inputs  36h2 sample and pair estimates, 36h3 ratios, 36h4 site estimates
# Outputs  36_architecture/tables/{ratios.tsv,ratio_review_samples.tsv,
#          interaction_recount.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36o_ratio_review.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
data <- readRDS(file.path(out, "matched.rds"))
sample <- after_export(data$samples)
ratios <- after_export(fread(file.path(out, "development_ratios.tsv")))
sites <- after_export(fread(file.path(out, "within_regions.tsv")))
matched <- after_export(data$effects)
assays <- c("pc","u10_near","transAB","mc","hmc","total","fraction")

# 36o.1  Rebuild from the printed gain and loss columns -------------------
# The earlier matched calculation saved the difference separately. Use
# only the two arm measurements here. Their last printed digits can differ.
rows <- sample[match == "mid" & mode == "value" & assay %in% assays]
rows[, group := column %/% (.N %/% 4L), by = assay]
rows[, contrast := gain - loss]
print(rows[assay == "hmc", .(track, group, gain, loss, contrast)])
results <- list()
for (name in assays) {
    values <- rows[assay == name][order(column)]
    n <- if (name %in% c("pc","u10_near","transAB")) 3L else 4L
    stopifnot(nrow(values) == 4L * n, all(values$column == seq_len(nrow(values)) - 1L))
    average <- values[, mean(contrast), keyby = group]$V1
    early <- average[2L] - average[1L]
    adult <- average[4L] - average[3L]
    control_age <- average[3L] - average[1L]
    mutant_age <- average[4L] - average[2L]
    interaction <- mutant_age - control_age
    ratio <- mutant_age / control_age
    stopifnot(abs(interaction - (adult - early)) < 1e-12)
    comparison <- ratios[match == "mid" & assay == name]
    stopifnot(max(abs(c(control_age, mutant_age, ratio) - c(comparison$age_c,comparison$age_m,comparison$ratio))) < 1e-8)
    results[[name]] <- data.table(assay = name, early, adult, development_ctrl = control_age,
                     development_mut = mutant_age, interaction, ratio)
}
summary <- rbindlist(results)
print(summary)

# 36o.2  Recover the primary interaction at the dyad level -----------------
# Using all dyads in the matched windows must recover the direct matched
# regional contrast. Never substitute the site-weighted pooled mean for
# the original equal weight per region pair.
marks <- c("hmc","mc","total")
a <- sites[mask == "all" & contrast == "interaction" & measure %in% marks]
b <- matched[match == "mid" & mode == "value" & contrast == "interaction" & assay %in% marks]
recount <- data.table(assay = a$measure, dyads = a$estimate, pairs = b$estimate[match(a$measure, b$assay)])
recount[, arm_means := summary$interaction[match(assay, summary$assay)]]
print(recount)
stopifnot(all(abs(recount$dyads - recount$pairs) < 1e-8))
write_precise(rows,file.path(out, "ratio_review_samples.tsv"))
write_precise(summary,file.path(out,"ratios.tsv"))
write_precise(recount,file.path(out, "interaction_recount.tsv"))
cat("Saved the seven independently reconstructed developmental ratios in", out, "\n")
