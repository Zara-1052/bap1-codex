# 34_regional/section_34l3_other_chromosomes.R
# Do early contacts with other chromosomes track adult CG composition?
# Unit  a 100 kb bin supported by at least three 25 kb children and all maps
# Inputs  34f measurements, 33g3 replicate profiles for two choices of partners
# Outputs  34_regional/tables/trans_axis_{bins.tsv.gz,relabel.tsv,pairs.tsv,
#          profile.rds,excluded.rds,assignments.tsv.gz}
# Working directory  research/R. Rscript 34_regional/section_34l3_other_chromosomes.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
source("34_regional/block_means.R")
source("34_regional/label_contrasts.R")
out <- "34_regional/tables"
maps <- "33_compartments/tables/trans"
d <- regional_bins(out)
keys <- c("chrom","b100")

# 34l3.1  Average local measurements before joining the 100 kb contact map
# Every observed 25 kb child has equal weight. Leave missing children
# out of the denominator. Use the same rule for every assay.
fields <- unique(c(early_state,early_marks,current_fields,early_dna,early_pc,pc_change,
                   "adult_ctrl","P13_ctrl",unname(age_targets)))
blocks <- regional_blocks(d, fields, 4L)
parents <- cbind(blocks$key, as.data.table(blocks$mean), n = blocks$n)
setnames(parents, "block","b100")
x <- parents[blocks$eligible]
excluded <- list(too_few_children = parents[!blocks$eligible, .(chrom,b100,n)])
for (panel in c("replicates","pure_early")) {
    map <- readRDS(file.path(maps,paste0(panel,".rds")))
    stopifnot(!anyDuplicated(x, by = keys), !anyDuplicated(map, by = keys))
    excluded[[paste0(panel,"_no_map")]] <- x[!map, on = keys, .(chrom,b100,n)]
    excluded[[paste0(panel,"_no_dna")]] <- map[!x, on = keys, .(chrom,b100)]
    x <- merge(x, map, by = keys, sort = FALSE)
    cat(panel, nrow(x), "common bins\n")
}
setorderv(x, keys)
saveRDS(excluded, file.path(out,"trans_axis_excluded.rds"))
print(vapply(excluded, nrow, 1L))

# 34l3.2  Relabel libraries and measure all nine observed pairs ----------
# A trans association could be driven by one library. Compare all 20
# balanced assignments with the true split, counting both signs of
# each contrast in the absolute comparison. Test each age separately.
weights <- genotype_contrasts(3L)
targets <- as.matrix(x[, unname(age_targets), with = FALSE])
colnames(targets) <- names(age_targets)
outcome_ranks <- rank_columns(targets)
# The first definition compares affinity for stable A versus B. Its
# full release and the P12-only reference are defined in 33g1.
early_example <- as.matrix(x[, paste("P13",hic_libraries,"balanced_AoverB",sep = "_"), with = FALSE])
first <- signed_changes(early_example, weights)
print(data.table(x[1:3, ..keys], change = first[1:3,1], share = targets[1:3,"fraction"]))
stopifnot(max(abs(first[,1] - (rowMeans(early_example[,4:6]) - rowMeans(early_example[,1:3])))) < 1e-12)
summaries <- comparisons <- assignments <- list()
for (age in contact_ages) for (method in trans_metrics) {
    id <- paste(age,method,sep = "_")
    columns <- paste(age,hic_libraries,method,sep = "_")
    profile <- as.matrix(x[, ..columns])
    changes <- signed_changes(profile, weights)
    rho <- crossprod(rank_columns(changes), outcome_ranks)
    observed <- rho[1,]
    exceed <- colSums(sweep(abs(rho), 2L, abs(observed) - 1e-10, ">="))
    summaries[[id]] <- data.table(age, contact_measure = method, outcome = names(age_targets),
                        bins = nrow(x), rho = observed, n_abs_ge_of_20 = exceed)
    assignments[[id]] <- data.table(age, contact_measure = method, control_indices = colnames(weights),
                                     as.data.table(rho))
    pairs <- pair_changes(profile)
    pair_rho <- crossprod(rank_columns(pairs$delta), outcome_ranks)
    comparisons[[id]] <- data.table(age, contact_measure = method,
        control = hic_libraries[pairs$control], mutant = hic_libraries[3L + pairs$mutant], as.data.table(pair_rho))
    x[, (paste0("d_",id)) := changes[,1L]]
    x[, (paste0("m_",id)) := replicate_means(profile)]
}
tests <- rbindlist(summaries)
print(tests[outcome == "fraction"])
write_precise(tests, file.path(out,"trans_axis_relabel.tsv"))
write_precise(rbindlist(comparisons), file.path(out,"trans_axis_pairs.tsv"))
write_precise(rbindlist(assignments), file.path(out,"trans_axis_assignments.tsv.gz"))
measures <- grep("^[dm]_",names(x),value = TRUE)
compact <- c(keys,"n",pc_change,early_pc,ub_change,k36_change,unname(age_targets),measures)
write_precise(x[, ..compact], file.path(out,"trans_axis_bins.tsv.gz"))
saveRDS(x,file.path(out,"trans_axis_profile.rds"))
cat("Saved all 100 kb keys, measurements, pairs and reassignments in", out, "\n")
