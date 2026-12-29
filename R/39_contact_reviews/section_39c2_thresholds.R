# 39_contact_reviews/section_39c2_thresholds.R
# How much does strict handling of contact ties change the rank contrast?
# Unit  one raw single-pixel triplet at a 1.5-fold or twofold cutoff
# Inputs  39a effective depths, 38n measured grid and 39c tie identities
# Outputs  tables/strict_ratio.tsv and strict_ratio_masks.rds
# Working directory  research/R. Rscript 39_contact_reviews/section_39c2_thresholds.R
#
# The original study used a signed normalized difference. An early review
# comparing the two untransformed sides failed the 1.5-fold support check.
# Keep both calculations. The twofold raw-pixel estimates are an added
# diagnostic, since that geometry's twofold effects were not in the paper.

source("39_contact_reviews/partner_data.R")
source("39_contact_reviews/partner_matching.R")
out <- review_dir
study <- partner_population("grid")
d <- study$rows
y <- study$values
ties <- fread(file.path(out, "margin_ties.tsv.gz"))
results <- membership <- list()
for (age in c("P13", "adult")) {
    contact <- partner_scores(d, method = "raw_one", age = age)
    for (side in c("same", "other")) for (cutoff in c(1.5, 2)) {
        a <- if (side == "same") contact$same else contact$other
        b <- if (side == "same") contact$other else contact$same
        vote <- preference_screen(a, b, cutoff)
        strict <- a > cutoff * b
        changed <- which(vote != strict)
        expected <- ties[selection == age & arm == side & ratio == cutoff, row]
        stopifnot(all(changed - 1L == expected), all(a[changed] == cutoff * b[changed]))
        key <- paste(age, side, cutoff)
        membership[[key]] <- list(normalized = which(vote), direct = which(strict))
        for (mark in c("F", "T")) {
            estimates <- lapply(membership[[key]], function(i) {
                w <- review_weight(d$focal[i])
                first <- cross_triplet(y, i, 1L, mark)
                second <- cross_triplet(y, i, 2L, mark)
                a <- fixed_statistics(first, w, d$chrom_id[i])
                b <- fixed_statistics(second, w, d$chrom_id[i])
                review_interval((a[, "rho_gap"] + b[, "rho_gap"]) / 2)
            })
            old <- estimates$normalized
            new <- estimates$direct
            results[[paste(key, mark)]] <- data.table(age, side, cutoff, mark,
                normalized = sum(vote), direct = sum(strict), changed = length(changed),
                original_gap = old[1], original_lower = old[2], original_upper = old[3],
                direct_gap = new[1], direct_lower = new[2], direct_upper = new[3],
                delta = new[1] - old[1], sign_changed = sign(new[1]) != sign(old[1]),
                decision_changed = (new[2] > 0 | new[3] < 0) != (old[2] > 0 | old[3] < 0))
        }
    }
}
summary <- rbindlist(results)
print(summary)
saveRDS(membership, file.path(out, "strict_ratio_masks.rds"))
write_precise(summary, file.path(out, "strict_ratio.tsv"))
cat("Saved strict and normalized single-pixel thresholds in", out, "\n")
