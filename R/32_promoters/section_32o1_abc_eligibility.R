# 32_promoters/section_32o1_abc_eligibility.R
# Could apparent loss of a contact instead be loss of promoter eligibility?
# Unit  one selected element-gene pair, keyed by chromosome, both ends and gene symbol
# Inputs  original 32f genes and elements, Step 6 links and both excluded-gene prediction files
# Outputs  32_promoters/tables/abc/{source,repaired}.rds, abc_denominators.tsv,
#          abc_recovery.tsv and abc_restored_pairs.tsv.gz
# Working directory  research/R. Rscript 32_promoters/section_32o1_abc_eligibility.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/abc_pairs.R")
setDTthreads(1L)
root <- "32_promoters/tables"
out <- file.path(root, "abc")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
abc <- file.path(mariner, "abc")
predictions <- file.path(abc, "repo/results")
files <- file.path(abc, "results", c("delta_abc_all_pairs.tsv", "delta_abc_with_rnaseq.tsv"))
copy_file <- file.path(mariner, "data/tsvs/figure_4_abc_analysis/4A_delta_abc_with_rnaseq.tsv")
stopifnot(digest::digest(file = files[2], algo = "sha256") == digest::digest(file = copy_file, algo = "sha256"))
minimum_activity <- .30
score_limit <- .02
genes <- readRDS(file.path(root, "genes.rds"))
elements <- readRDS(file.path(root, "elements.rds"))
rna <- readRDS(file.path(root, "rna_adult.rds"))

# 32o1.1  Start with the original selection, including ChrX and Cre overlaps
# A source link had to pass 0.02 in at least one genotype. The lab's
# two complete above-eligibility input files were no longer present.
# The retained thresholded predictions select a different population. Keep
# the symmetric difference for the membership audit in 32o4.
source <- as.data.table(tsv_decimal(files[1]))
paired <- as.data.table(tsv_decimal(files[2]))
stopifnot(!anyDuplicated(source, by = pair_key), !anyDuplicated(paired, by = pair_key),
          all(source$ABC.Score_WT >= score_limit | source$ABC.Score_KO >= score_limit))
subset <- source[TargetGene %in% rna$name]
index <- paired[subset, on = pair_key, which = TRUE]
rna_index <- match(subset$TargetGene, rna$name)
stopifnot(!anyNA(index), length(index) == nrow(paired),
          max(abs(paired$log2FC[index] - rna$adult_lfc[rna_index])) < 5.01e-7)
populations <- list(all = source, RNA = paired)
count <- rbindlist(lapply(names(populations), function(label) {
    x <- populations[[label]]
    masks <- list(all = rep(TRUE, nrow(x)), both_positive = x$hic_data_wt & x$hic_data_ko,
        either_positive = x$has_hic_either, both_zero = !x$has_hic_either,
        inactive_WT = x$hic_contact_pl_scaled_adj_WT == 0, inactive_KO = x$hic_contact_pl_scaled_adj_KO == 0,
        "other promoter" = x$class == "promoter", nonpromoter = x$class != "promoter",
        "nonpromoter ≥20 kb" = x$class != "promoter" & x$distance >= 20000, "all <20 kb" = x$distance < 20000)
    rbindlist(lapply(names(masks), function(name) {
        use <- masks[[name]]
        data.table(cohort = label, subset = name, pairs = sum(use), all_pairs = nrow(x),
                   genes = uniqueN(x$TargetGene[use]), all_genes = uniqueN(x$TargetGene))
    }))
}))
print(count)
fwrite(count, file.path(out, "abc_denominators.tsv"), sep = "\t")

# 32o1.2  Match the promoter by its exact name and chromosome ----------------
# Missingness affected all five scores in the same condition. Check the
# original promoter activity cutoff before retrieving any excluded value.
g <- match(source$TargetGene, genes$name)
stopifnot(!anyNA(g), all(source$chr == genes$chrom[g]),
          all(abs(source$distance - abs((source$start + source$end) / 2 - genes$tss[g])) <= .01))
fields <- c("quant_wt", "quant_ko", "tss", "primary", "adult_lfc")
source[, (fields) := genes[g, fields, with = FALSE]]
rna_id <- paired[source, on = pair_key, which = TRUE]
source[, c("log2FC", "padj") := .(paired$log2FC[rna_id], paired$padj[rna_id])]
recovered <- threshold <- list()
for (genotype in c("WT","KO")) {
    label <- tolower(genotype)
    missing <- source[[paste0("hic_contact_pl_scaled_adj_", genotype)]] == 0
    gate <- source[[paste0("quant_", label)]] < minimum_activity
    columns <- paste0(pair_fields, "_", genotype)
    stopifnot(all(missing == gate), all(as.matrix(source[missing, ..columns]) == 0))
    absent <- source[missing, c(pair_key, "distance"), with = FALSE]
    absent[, index_row := which(missing) - 1L]
    folder <- file.path(predictions, paste0(genotype, "_cerebellum"), "Predictions")
    above <- as.data.table(tsv_decimal(file.path(folder, "EnhancerPredictionsFull_threshold0.02_self_promoter.tsv"),
                                      c(pair_key, "isSelfPromoter", "ABC.Score")))
    threshold[[genotype]] <- above[isSelfPromoter == FALSE, ..pair_key]
    path <- file.path(folder, "EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz")
    values <- missing_measurements(path, absent)
    values[, reinstated_condition := genotype]
    recovered[[genotype]] <- values
    cat(genotype, nrow(values), "recovered pairs from", uniqueN(values$TargetGene), "genes\n")
}
independent <- unique(rbindlist(threshold), by = pair_key)
lost <- source[!independent, on = pair_key]
extra <- independent[!source, on = pair_key]
cat(nrow(independent), "pairs in the thresholded files,", nrow(lost), "source only,", nrow(extra), "prediction only\n")
saveRDS(list(independent = independent, lost = lost, extra = extra), file.path(out, "threshold_selection.rds"))

# 32o1.3  Compare the historical and restored decomposition on identical links
# Do not convert newly recovered values into extra unselected pairs.
changes <- rbindlist(recovered)
fixed <- restore_abc_pairs(source, changes)
element <- elements[fixed, on = .(chrom = chr, start, end), which = TRUE]
stopifnot(!anyNA(element), all(abs(elements$act_wt[element] - fixed$activity_base_WT) <= 1e-6),
          all(abs(elements$act_ko[element] - fixed$activity_base_KO) <= 1e-6))
fixed[, away_tss := elements$away_tss[element]]
fixed[, source_missing := restored_genotype != "neither"]
original <- abc_components(source)
restored <- abc_components(fixed)
stopifnot(all(abs(original$dAC - original$delta_unnorm) <= .0000011),
          all(abs(original$dABC - original$delta_ABC) <= .0000011))
i <- changes$index_row + 1L
stopifnot(all(source$TargetGene[i] == changes$TargetGene))
changes[, c("dABC_source","dAC_source","log2FC","padj","dABC_fixed","dAC_fixed") :=
        list(original$dABC[i], original$dAC[i], original$log2FC[i], original$padj[i], restored$dABC[i], restored$dAC[i])]
changes[, dABC_reversed := dABC_source * dABC_fixed < 0]
changes[, dAC_reversed := dAC_source * dAC_fixed < 0]
changes[, lost_threshold := abs(dABC_fixed) <= .01]
totals <- list()
for (cohort in c("all", "RNA")) {
    d <- if (cohort == "all") changes else changes[!is.na(log2FC)]
    for (condition in c("WT","KO","either")) {
        v <- if (condition == "either") d else d[reinstated_condition == condition]
        totals[[paste(cohort, condition)]] <- data.table(cohort, restored = condition,
                pairs = nrow(v), genes = uniqueN(v$TargetGene), reversed_normalized = sum(v$dABC_reversed),
                reversed_product = sum(v$dAC_reversed), "at_or_below_0.01_after_recovery" = sum(v$lost_threshold),
                "opposite_and_above_0.01_after_recovery" = sum(v$dABC_reversed & !v$lost_threshold))
    }
}
print(rbindlist(totals))
saveRDS(original, file.path(out, "source.rds"))
saveRDS(restored, file.path(out, "repaired.rds"))
write_precise(changes, file.path(out, "abc_restored_pairs.tsv.gz"))
fwrite(rbindlist(totals), file.path(out, "abc_recovery.tsv"), sep = "\t")
cat("Saved the same links on both sides of the promoter correction in", out, "\n")
