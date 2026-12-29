# 32_promoters/section_32o4_selection_audit.R
# Could the thresholded public-facing ABC tables substitute for the Step 6 input?
# Unit  an element-gene link under one historical genotype gate
# Inputs  32o1 original pair table and the retained ABC prediction subsets
# Outputs  32_promoters/tables/abc/selection_identity.tsv, selection_margins.rds
# Working directory  research/R. Rscript 32_promoters/section_32o4_selection_audit.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/abc_pairs.R")
setDTthreads(1L)
out <- "32_promoters/tables/abc"
folder <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/abc/repo/results")
original <- readRDS(file.path(out, "source.rds"))
before <- readRDS(file.path(out, "threshold_selection.rds"))
results <- missing <- list()
for (genotype in c("WT","KO")) {
    directory <- file.path(folder, paste0(genotype, "_cerebellum/Predictions"))
    released <- as.data.table(tsv_decimal(file.path(directory, "EnhancerPredictionsFull_threshold0.02_self_promoter.tsv"),
                   c(pair_key, "class", "ABC.Score", "TargetGeneIsExpressed", "isSelfPromoter")))
    selected <- released[isSelfPromoter == FALSE]
    field <- paste0("ABC.Score_", genotype)
    source <- original[get(field) >= .02]
    # The thresholded file includes nonexpressed targets but omits
    # other-gene promoters. Compare only its directly testable overlap.
    testable <- selected[TargetGeneIsExpressed == TRUE]
    stopifnot(!anyDuplicated(selected, by = pair_key), !any(selected$class == "promoter"))
    full <- source[class != "promoter"]
    matched <- full[testable, on = pair_key, which = TRUE]
    stopifnot(!anyNA(matched), all(full[[field]][matched] == testable$ABC.Score))
    margin <- full[!testable, on = pair_key]
    missing[[genotype]] <- margin
    results[[genotype]] <- data.table(genotype, passing_step6 = nrow(source), other_promoter = sum(source$class == "promoter"),
             published_nonself = nrow(selected), below_promoter_gate = sum(!selected$TargetGeneIsExpressed),
             directly_compared = length(matched), missing_nonpromoter = nrow(margin),
             missing_equal_cutoff = sum(margin[[field]] == .02))
}
summary <- rbindlist(results)
print(summary)
cat(nrow(before$lost), "Step 6 only and", nrow(before$extra), "thresholded-table only pairs across genotypes\n")
saveRDS(missing, file.path(out, "selection_margins.rds"))
fwrite(summary, file.path(out, "selection_identity.tsv"), sep = "\t")
cat("Saved matched scope of the two ABC selections in", out, "\n")
