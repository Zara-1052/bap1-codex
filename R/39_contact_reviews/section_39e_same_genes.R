# 39_contact_reviews/section_39e_same_genes.R
# Can the same two genes at the same separation favor opposite contacts?
# Unit  one triplet in a matched stratum of a focal and neighboring gene
# Inputs  38c and 38n measured grid, partner data with 39a effective depths
# Outputs  tables/paired_support.tsv, paired.tsv.gz, assignments.tsv.gz,
#          paired_weights/ and unsupported.tsv
# Working directory  research/R. Rscript 39_contact_reviews/section_39e_same_genes.R

source("39_contact_reviews/partner_data.R")
source("39_contact_reviews/partner_matching.R")
out <- review_dir
folder <- file.path(out, "paired_weights")
dir.create(folder, showWarnings = FALSE)
study <- partner_population("grid")
d <- study$rows
y <- study$values
young <- partner_scores(d)
old <- partner_scores(d, age = "adult")
ratio <- 1.5
rules <- c("unmatched", "genes", "lag", "center", "near")

# 39e.1  Inspect which side is more frequently contacted --------------------
# +1 points within the gene and -1 across the boundary. Repeating the
# choice at both ages fixes that direction by construction.
sign_young <- sign(young$same - young$other)
sign_old <- sign(old$same - old$other)
strong <- as.integer(young$same > ratio * young$other) - as.integer(young$other > ratio * young$same)
strong_old <- as.integer(old$same > ratio * old$other) - as.integer(old$other > ratio * old$same)
both <- ifelse(strong == strong_old, strong, 0L)
votes <- list(any = sign_young, "repeat" = ifelse(sign_young == sign_old, sign_young, 0L),
    strong = strong, both_strong = both, whole15 = sign_young * d$inside15,
    both_strong15 = both * d$inside15)
example <- match_contacts(d, "lag", strong)$arms
for (arm in example) print(head(arm[, .(focal, partner, steps, row, n_bin, n_group, weight)]))
print(table(P13 = strong, adult = strong_old))

# 39e.2  Both sides must be supported in the same chromosomes ----------------
# Weights depend on the number of qualified positions and matching strata
# within each gene. Record failed comparisons, including near-center rules.
support <- estimates <- assignment <- rejected <- list()
for (selection in names(votes)) for (rule in rules) {
    trial <- paste(selection, rule, sep = "_")
    matched <- match_contacts(d, rule, votes[[selection]])
    arms <- matched$arms
    genes <- vapply(arms, function(x) uniqueN(x$focal), integer(1))
    chrom <- lapply(arms, function(x) sort(unique(d$chrom_id[x$row])))
    ok <- length(arms) == 2L && min(genes) >= 40L && length(chrom$same) >= 10L &&
          identical(chrom$same, chrom$other)
    saveRDS(matched, file.path(folder, paste0(trial, ".rds")))
    if (!ok) {
        rejected[[trial]] <- data.table(selection, matching = rule,
            same = if (length(genes)) genes[1] else 0L, other = if (length(genes)) genes[2] else 0L,
            chromosomes = if (length(chrom)) length(chrom$same) else 0L)
        next
    }
    comparisons <- list()
    for (side in names(arms)) {
        x <- arms[[side]]
        i <- x$row
        w <- x$weight
        support[[paste(trial, side)]] <- data.table(selection, matching = rule, favored = side,
            n = length(i), nchr = length(chrom[[side]]), genes = uniqueN(d$focal[i]),
            partners = uniqueN(d$partner[i]), central_bins = uniqueN(d[i], by = c("chrom", "center")),
            genomic_kb = weighted.mean(5 * d$steps[i], w),
            P13_ratio = weighted.mean(young$same[i], w) / weighted.mean(young$other[i], w),
            adult_ratio = weighted.mean(old$same[i], w) / weighted.mean(old$other[i], w),
            adult_same = weighted.mean(.5 + .5 * sign(old$same[i] - old$other[i]), w))
        if (selection == "any" && rule %in% c("near", "lag", "genes")) {
            assignment[[paste(trial, side)]] <- data.table(assignment = rule, arm = side, triple = i - 1L, weight = w)
        }
        changes <- list()

        # 39e.3  Two crossed batches, six chemical readouts -----------------
        # For each side compare a rank and a raw covariance estimate. The
        # effective number of sample replicates remains fixed during omissions.
        for (mark in labels) {
            a <- cross_triplet(y, i, 1L, mark)
            b <- cross_triplet(y, i, 2L, mark)
            first <- fixed_statistics(a, w, d$chrom_id[i])
            second <- fixed_statistics(b, w, d$chrom_id[i])
            if (mark %in% c("F", "T")) {
                direct <- partner_statistics(a, w)
                fields <- c("rho_same", "rho_other", "rho_gap", "closer", "r_gap")
                stopifnot(max(abs(first[1, fields] - direct[fields])) < 1e-9)
            }
            changes[[mark]] <- (first + second) / 2
        }
        changes$FminusT <- changes$F - changes$T
        changes$HminusT <- changes$H - changes$T
        comparisons[[side]] <- changes
    }

    # 39e.4  Subtract the two contact choices within *each* omission --------
    comparisons$difference <- Map("-", comparisons$same, comparisons$other)
    for (side in names(comparisons)) for (target in names(comparisons[[side]])) {
        values <- comparisons[[side]][[target]]
        interval <- apply(values, 2L, review_interval)
        estimates[[paste(trial, side, target)]] <- data.table(selection, matching = rule,
            favored = side, target = target, metric = colnames(values), estimate = interval[1, ],
            genomic_lo = interval[2, ], genomic_hi = interval[3, ])
    }
    cat(selection, rule, genes[1], genes[2], "genes. Difference in share advantage",
        comparisons$difference$F[1, "rho_gap"], "\n")
}
results <- rbindlist(estimates)
summary <- rbindlist(support)
print(summary[selection == "strong" & matching == "lag"])
print(results[selection == "strong" & matching == "lag" & metric == "rho_gap" & target %in% c("F", "T", "FminusT")])
print(rbindlist(rejected))
write_precise(summary, file.path(out, "paired_support.tsv"))
write_precise(results, file.path(out, "paired.tsv.gz"))
write_precise(rbindlist(assignment), file.path(out, "assignments.tsv.gz"))
fwrite(rbindlist(rejected), file.path(out, "unsupported.tsv"), sep = "\t")
cat("Saved matched and unmatched comparisons and all assigned weights in", out, "\n")
