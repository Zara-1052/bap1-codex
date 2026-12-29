# 38_gene_contacts/section_38p3_residuals.R
# How much of the same-gene association remains after adjusting for state?
# Unit  unique 5 kb bins in prediction, then contact triplets for comparison
# Inputs  38c bins, 38d1 chromatin, RNA and PC1, 38n2 control contacts
# Outputs  tables/adjusted_*.rds, models_*.tsv, residuals_*.tsv, adjustments/
# Working directory  research/R. Rscript 38_gene_contacts/section_38p3_residuals.R
#
# Adjusting for RNA and chromatin changes may remove part of the biological
# response itself. These are sensitivity analyses, without a causal ordering.

source("38_gene_contacts/partner_models.R")
out <- gene_table_dir
folder <- file.path(out, "adjustments")
dir.create(folder, showWarnings = FALSE)
grid <- readRDS(file.path(out, "grid.rds"))
states <- readRDS(file.path(out, "states.rds"))
t <- contact_population("grid")$triplets
positions <- grid_index(t, grid)
penalty <- .02
groups <- c("all", "female", "male")
groups <- groups[seq.int(as.integer(Sys.getenv("GENIC_DONOR_START", "1")), length(groups))]
selections <- c("all", "same", "other", "P13_other15", "P13_same15", "both_other15", "both_other")
stopifnot(identical(grid[, ..scale_keys], states[, ..scale_keys]))

# 38p.7  List all predictor blocks, including their time point ----------------
# P12 endpoints come from the earlier cohort. The opposite-sex baseline
# models also use adult DNA, with no overlap with the outcome pools.
histones <- grep("^c_", names(states), value = TRUE)
responses <- grep("^d_", names(states), value = TRUE)
stopifnot(length(histones) == 10L, length(responses) == 10L)
rna <- c("ar_tpm", "ar_tpm2", local_rna)
rna_change <- c("ar_lfc", "cov_d", "near_100_d", "near_500_d")
pc <- c("P13_ctrl", "adult_ctrl")
pc_change <- c("P13_change", "adult_change")
adult <- c("C_T", "C_H", "C_T2", "C_H2", "C_TH")
before <- c(geometry, early)
control <- c(before, rna, pc, histones)
spec <- list(raw = character(), geometry = geometry, P12 = before, RNA_control = c(before, rna),
    RNA_response = c(before, rna, rna_change), reference = control, plus_PC = c(control, pc_change),
    plus_RNA = c(control, rna_change), plus_marks = c(control, responses), all = c(control, rna_change, pc_change, responses))
print(spec[c("geometry", "all")])
pref <- contact_masks(contact_preference(t), full = FALSE)
for (donor in groups) {
    terms <- spec
    observed <- cbind(states, dna_features(grid, "P", 0:3))
    observed[, ar_tpm2 := ar_tpm^2]
    marks <- c("T", "F", "H", "M")
    if (donor != "all") {
        marks <- c("T", "F")
        opposite <- if (donor == "male") 8:9 else 10:11
        observed <- cbind(observed, dna_features(grid, "C", opposite))
        terms <- c(spec[c("raw", "reference", "all")], list(DNA = c(before, adult),
                   reference_DNA = c(control, adult), all_DNA = c(spec$all, adult)))
    }

    # 38p.8  One measured set for every model in this donor comparison -------
    # The exclusion rule applies at all three positions. A gene can retain
    # some comparisons when another part of that gene lacks a predictor.
    y <- bin_changes(grid, donor, marks)
    measured <- complete.cases(observed[, terms$all, with = FALSE])
    complete <- rowSums(matrix(measured[positions], ncol = 3L)) == 3L
    choices <- lapply(pref[selections], function(x) x & complete)
    cat(donor, sum(measured), "bins,", sum(complete), "triplets in", uniqueN(t$focal[complete]), "focal genes\n")
    model <- residual_profiles(grid, observed, y, terms, measured, penalty)
    saveRDS(model$residuals, file.path(out, paste0("adjusted_", donor, ".rds")))
    details <- cbind(donors = donor, model$summary)
    write_precise(details, file.path(out, paste0("models_", donor, ".tsv")))
    saveRDS(list(terms = terms, fits = model$models, measured = measured, choices = choices),
            file.path(folder, paste0(donor, "_models.rds")))

    # 38p.9  Compare raw and residual DNA responses at the same positions ----
    results <- list()
    for (name in names(terms)) {
        trial <- residual_comparisons(t, positions, model$residuals, name, marks, choices)
        results[[name]] <- trial$table
        saveRDS(trial$statistics, file.path(folder, paste0(donor, "_", name, ".rds")))
        cat("Compared", donor, name, "across", length(choices), "contact selections\n")
    }
    table <- rbindlist(results)
    print(table[group == "P13_other15" & target %in% c("T", "F", "F-T") & stat == "rho_gap"])
    write_precise(table, file.path(out, paste0("residuals_", donor, ".tsv")))
}
cat("Saved held-out residuals and matched comparisons in", out, "\n")
