# 38_gene_contacts/section_38p4_reference_models.R
# Can normal granule-cell activity predict the apparent partner association?
# Unit  a held-out DNA bin, then a triplet restricted to complete annotations
# Inputs  38c grid, 38d control measurements and external references, 38n contacts
# Outputs  tables/reference_{residuals.rds,model.tsv,comparisons.tsv}, adjustments/
# Working directory  research/R. Rscript 38_gene_contacts/section_38p4_reference_models.R

source("38_gene_contacts/partner_models.R")
out <- gene_table_dir
folder <- file.path(out, "adjustments")
dir.create(folder, showWarnings = FALSE)
grid <- readRDS(file.path(out, "grid.rds"))
states <- readRDS(file.path(out, "states.rds"))
normal <- readRDS(file.path(out, "external.rds"))
t <- contact_population("grid")$triplets
index <- grid_index(t, grid)
keys <- c(scale_keys, "gene_id")
stopifnot(identical(states[, ..keys], normal[, ..keys]), identical(grid[, ..scale_keys], normal[, ..scale_keys]))
penalty <- .02

# 38p.10  Keep normal-reference and laboratory estimates distinguishable ----
# RNA at the gene is measured by whole-transcript abundance. Local RNA
# comes from 25 kb bins and neighborhoods. A separate developmental study
# supplied the three H3K27ac ages.
all_external <- c(reference_granule, reference_other, reference_ac)
extra <- list(granule = reference_granule, other = reference_other, P7 = "P7_gc", adult = "adult_gc",
    acetyl = reference_ac, external = all_external, own = "ar_tpm", local = local_rna,
    both = c(local_rna, "ar_tpm"), joint = c(all_external, local_rna, "ar_tpm"))
basic <- c(geometry, early)
data <- cbind(states, normal[, setdiff(names(normal), keys), with = FALSE], dna_features(grid, "P", 0:3))
for (key in extra$joint) set(data, j = paste0(key, "2"), value = data[[key]]^2)
models <- list(raw = character(), shape = geometry, P12 = basic)
for (name in names(extra)) {
    values <- c(extra[[name]], paste0(extra[[name]], "2"))
    models[[name]] <- c(basic, values)
    if (name %in% c("granule", "other", "acetyl", "external")) models[[paste0(name, "_only")]] <- c(geometry, values)
}
print(models[c("granule", "granule_only", "joint")])

# 38p.11  A single completeness screen precedes all nested fits -------------
# The later response of chromatin does not enter any model in this block.
measured <- complete.cases(data[, models$joint, with = FALSE])
complete <- rowSums(matrix(measured[index], ncol = 3L)) == 3L
y <- bin_changes(grid, "all", c("T", "F"))
fit <- residual_profiles(grid, data, y, models, measured, penalty)
details <- fit$summary[, .(model, outcome = target, q2, bins, terms)]
write_precise(details, file.path(out, "reference_model.tsv"))
saveRDS(fit$residuals, file.path(out, "reference_residuals.rds"))
pref <- contact_masks(contact_preference(t), full = FALSE)
choices <- lapply(pref[reference_sets], function(use) complete & use)
saveRDS(list(terms = models, fits = fit$models, measured = measured, choices = choices),
        file.path(folder, "external_models.rds"))
cat(sum(measured), "bins and", sum(complete), "triplets available for normal-reference models\n")

# 38p.12  Re-evaluate the same contact selections after adjustment ----------
results <- list()
for (name in names(models)) {
    trial <- residual_comparisons(t, index, fit$residuals, name, c("F", "T"), choices)
    results[[name]] <- trial$table
    saveRDS(trial$statistics, file.path(folder, paste0("reference_", name, ".rds")))
    cat("Compared", name, "across six contact subsets\n")
}
table <- rbindlist(results)[order(model, group, target, stat)]
print(table[stat == "rho_gap" & group == "P13_other15" & target == "F"])
write_precise(table, file.path(out, "reference_comparisons.tsv"))
cat("Saved normal-reference transfer results in", out, "\n")
