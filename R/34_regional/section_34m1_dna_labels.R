# 34_regional/section_34m1_dna_labels.R
# How unusual is the observed association under paired DNA label exchanges?
# Unit  one of four sex-by-batch pairs of DNA pools across every eligible bin
# Inputs  34d DNA pools, 34f measurements and sample labels
# Outputs  34_regional/tables/evoc_relabel.tsv, evoc_label_pairs.tsv and evoc_assignments.tsv
# Working directory  research/R. Rscript 34_regional/section_34m1_dna_labels.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
source("34_regional/label_contrasts.R")
out <- "34_regional/tables"
d <- regional_bins(out)
raw <- regional_libraries(d, out)
metadata <- fread(file.path(out,"multi25_metadata.tsv"), colClasses = c(batch = "character"))
phenotypes <- c("total","fraction","hmc","mc")
fields <- c(ub_change,pc_change,k36_change,early_pc)
predictors <- as.matrix(d[, ..fields])
colnames(predictors) <- c("H2AK119ub","PC1","H3K36me2","early_PC1")

# 34m1.1  Exchange genotypes within, never across, batch and sex ----------
# Keep all bins of a given library together. Flipping a pair changes
# its contribution's sign. Both orientations count in an absolute test.
pairs <- c("F1","M1","F2","M2")
signs <- t(as.matrix(expand.grid(M2 = c(1,-1), F2 = c(1,-1), M1 = c(1,-1), F1 = c(1,-1))))
signs <- signs[pairs, ]
colnames(signs) <- apply(signs,2L,function(x) paste(ifelse(x > 0,"+","-"),collapse = ""))
print(signs)
stopifnot(ncol(signs) == 16L, all(signs[,1] == 1L))
tests <- mappings <- all_ranks <- list()
for (endpoint in phenotypes) {
    samples <- metadata[stage == "adult" & mark == endpoint][order(batch,sex,condition)]
    ctrls <- samples[condition == "ctrl"]
    muts <- samples[condition == "mut"]
    stopifnot(nrow(ctrls) == 4L, identical(ctrls$batch,muts$batch), identical(ctrls$sex,muts$sex),
              identical(paste0(toupper(substr(ctrls$sex,1,1)),ctrls$batch),pairs))
    mappings[[endpoint]] <- data.table(outcome = endpoint, pair = pairs, control = ctrls$track, mutant = muts$track)
    differences <- as.matrix(raw[, muts$track, with = FALSE]) - as.matrix(raw[, ctrls$track, with = FALSE])
    colnames(differences) <- pairs
    stopifnot(max(abs(100 * rowMeans(differences) - d[[adult_dna[[endpoint]]]])) < 1e-8)
    # The mean across oriented pairs and their sum have identical ranks.
    alternative <- signed_changes(differences, signs)
    rho <- crossprod(rank_columns(predictors), rank_columns(alternative))
    by_pair <- crossprod(rank_columns(predictors), rank_columns(differences))
    observed <- rho[,1L]
    n_ge <- rowSums(sweep(abs(rho),1L,abs(observed) - 1e-8,">="))
    tests[[endpoint]] <- data.table(outcome = endpoint, predictor = colnames(predictors),
        n = nrow(d), rho = observed, n_abs_ge = n_ge, permutations = ncol(signs), as.data.table(by_pair))
    all_ranks[[endpoint]] <- data.table(outcome = endpoint, orientation = colnames(signs), as.data.table(t(rho)))
}
summary <- rbindlist(tests)
print(summary[outcome %in% c("total","fraction")])
write_precise(summary, file.path(out,"evoc_relabel.tsv"))
fwrite(rbindlist(mappings), file.path(out,"evoc_label_pairs.tsv"), sep = "\t")
write_precise(rbindlist(all_ranks), file.path(out,"evoc_assignments.tsv"))
cat("Saved all paired assignments, effects and absolute ranks in", out, "\n")
