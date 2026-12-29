# 37_nuclear/section_37g_genotype.R
# Does Bap1 loss change the developmental strengthening of trans contacts?
# Unit  one library per log2 contrast for each of 12 lab samples
# Inputs  37f log2 contrasts and public maps. Outputs  37_nuclear/tables/
#          lab100_effects.tsv.gz, lab25_effects.tsv.gz and public_unmasked_changes.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37g_genotype.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("37_nuclear/partner_effects.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
studies <- c("lab100", "public_unmasked", "lab25")
requested <- Sys.getenv("HIC_NUCLEAR_STUDIES", "")
if (nzchar(requested)) studies <- strsplit(requested, ",", fixed = TRUE)[[1]]
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
order_of_samples <- c(paste0("P13_", samples), paste0("adult_", samples))
omissions <- c("none", paste0("chr", 1:19))

# 37g.1  Compare mutant minus control first, then subtract early from adult
# The interaction tests a change in the log2 development ratio. A loss at
# both ages can coexist with similar strengthening in the two genotypes.
for (study in intersect(studies, c("lab100", "lab25"))) {
    scores <- fread(file.path(out, paste0(study, "_contrasts.tsv.gz")))
    stopifnot(!anyDuplicated(scores, by = c("scale", "sample", "omit", "metric", "contrast")))
    example <- scores[scale == "balanced" & metric == "preference" & contrast == "enh_to_enh" & omit == "none"]
    print(example[, .(sample, log2, observed_over_conditional = 2^log2)])
    matrix_rows <- dcast(scores, scale + metric + contrast + sample ~ omit, value.var = "log2")
    effects <- matrix_rows[, {
        i <- match(order_of_samples, sample)
        stopifnot(length(i) == .N, !anyNA(i))
        table <- as.matrix(.SD[i, omissions, with = FALSE])
        stopifnot(all(is.finite(table)))
        age_effects(table)
    }, by = .(scale, metric, contrast)]
    effects[, study := study]
    setcolorder(effects, "study")
    print(effects[scale == "balanced" & metric == "preference" & contrast == "enh_to_enh",
                  .(test, percent, percent_lo, percent_hi, allocation_fraction)])
    write_precise(effects, file.path(out, paste0(study, "_effects.tsv.gz")))
}

# 37g.2  Public controls and Etv1 knockdowns are merged maps ----------------
# Only a log2 difference can be formed. These four observations do not
# provide the replicate variance used above.
if ("public_unmasked" %in% studies) {
    scores <- fread(file.path(out, "public_unmasked_contrasts.tsv.gz"))
    change <- dcast(scores[omit == "none"], scale + metric + contrast ~ sample, value.var = "log2")
    change[, d8 := d8_etv1KD - d8_ctrl_m6]
    change[, d14 := d14_etv1KD_NovaXP_setA - d14_ctrl_NovaXP_setA]
    change[, development := d14_ctrl_NovaXP_setA - d8_ctrl_m6]
    change[, interaction := d14 - d8]
    print(change[scale == "balanced" & metric == "preference" & contrast == "strong_vs_NC_to_enh"])
    write_precise(change, file.path(out, "public_unmasked_changes.tsv"))
}
cat("Saved contact effects and developmental comparisons in", out, "\n")
