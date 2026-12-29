# 38_gene_contacts/section_38k1_gain_and_rest.R
# Is the response to Bap1 loss different inside a gain peak and elsewhere?
# Unit  two disjoint sets of common CpGs in one nonoverlapping coding gene
# Inputs  38a per-site percentages, peak and accessibility flags
# Outputs  tables/paired_genes.rds, gene_arms/chr*.rds and match_support.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38k1_gain_and_rest.R
#
# This comparison preceded the equal-distance grid. It selects genes by
# H2AK119ub gain. The later analysis in 38c does not use this requirement.

source("38_gene_contacts/peak_arms.R")
out <- gene_table_dir
folder <- file.path(out, "gene_arms")
dir.create(folder, showWarnings = FALSE)
test_pools <- 8:11
minimum_cg <- 10L
first <- as.integer(Sys.getenv("ARM_FIRST_CHR", "1"))
stopifnot(first %in% 1:19)
genes <- readRDS(file.path(out, "genes.rds"))

# 38k.1  Inspect one gene before filtering the controls ---------------------
example <- read_genic("chr9")
example_id <- genes[name == "Kirrel3", row_id]
print(example[gene == example_id, .(CpGs = .N, average_H8 = mean(H8), average_T8 = mean(T8)), by = Up])
control <- control_bins(example, 1L)
print(head(cbind(example[gene == example_id, .(pos, Up, T8, T10, H8, H10)],
                 code = control$THearly[example$gene == example_id])))

# 38k.2  Test one restriction at a time -------------------------------------
# Count both sides after restriction. Every included gene needs ten CpGs
# per side. A site can be outside a gain and still lie in a loss peak.
restrictions <- function(site) {
    list(all = !is.na(site$Up), body = site$dist > 2000L, high_cov = site$min_depth >= 5L,
         outside_ATAC = !site$active, ATAC = site$active,
         versus_below = site$Up | site$Invariant, vs_unmarked = !(site$Invariant | site$Down))
}
# Return both arms of every retained gene. A fold labels the evaluation
# batch. Only the unrestricted-by-batch screen keeps all four stratum changes.
effects <- function(assignment, ch, label, fold, evaluate) {
    rows <- list()
    for (arm in c("inside", "rest")) {
        measured <- assignment[[arm]]
        delta <- arm_change(measured, evaluate)
        if (fold == "all") {
            for (j in 0:3) {
                single <- arm_change(measured, 8L + j)
                for (term in c("M", "H", "T", "F", "amount", "composition")) {
                    set(delta, j = paste0(term, j), value = single[[term]])
                }
            }
        }
        rows[[arm]] <- cbind(delta, test = label, arm = arm, fold = fold, chrom = ch)
    }
    rbindlist(rows)
}

# 38k.3  Hold out an adult batch when matching control DNA ------------------
# A common T/H/P12 bin contributes the smaller of the two site counts
# to the gene's total matched mass. The remaining CpGs in that bin still
# contribute to their own arm's mean. Unmatched uses the same held-out pools.
for (ch in autosomes[first:19]) {
    site <- read_genic(ch)
    sets <- restrictions(site)
    measured <- support <- list()
    for (label in names(sets)) {
        selected <- arm_means(site, sets[[label]], test_pools, minimum = minimum_cg)
        measured[[label]] <- effects(selected, ch, label, "all", test_pools)
        support[[label]] <- selected$strata
        cat(ch, label, length(selected$inside$gene), "paired genes\n")
    }
    for (training in 1:2) {
        fold <- as.character(3L - training)
        evaluate <- c(8L, 10L) + (2L - training)
        codes <- c(list(unmatched = NULL), control_bins(site, training))
        for (label in names(codes)) {
            key <- paste(label, fold, sep = "_")
            selected <- arm_means(site, sets$all, evaluate, codes[[label]], minimum = minimum_cg)
            support[[key]] <- selected$strata
            measured[[key]] <- effects(selected, ch, label, fold, evaluate)
            cat(ch, label, "evaluated in batch", fold, length(selected$inside$gene), "paired genes\n")
        }
    }
    record <- list(effects = rbindlist(measured, fill = TRUE, use.names = TRUE), support = support)
    saveRDS(record, file.path(folder, paste0(ch, ".rds")))
}

# 38k.4  Record every analysis population ----------------------------------
# The per-chromosome support lists retain counts of both arms in every
# observed control bin, including unmatched strata and excluded genes.
by_chr <- lapply(autosomes, function(ch) readRDS(file.path(folder, paste0(ch, ".rds")))$effects)
paired <- rbindlist(by_chr)
stopifnot(!anyDuplicated(paired, by = c("gene", "test", "arm", "fold")), min(paired$den) >= minimum_cg)
summary <- paired[, .(genes = .N, defined_share = sum(is.finite(F)), units = sum(den),
                     mean_T = mean(T), mean_M = mean(M), mean_H = mean(H)), by = .(test, fold, arm)]
print(summary)
saveRDS(paired, file.path(out, "paired_genes.rds"))
fwrite(summary, file.path(out, "match_support.tsv"), sep = "\t")
cat("Saved gene measurements and match support in", out, "\n")
