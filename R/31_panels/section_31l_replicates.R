# 31_panels/section_31l_replicates.R
# Which differences among six individual Hi-C libraries are visible before pooling?
# Unit  a replicate PC1 profile, then one score per library across a set of trans pairs
# Inputs  31b HOMER values, 31b2 reconstructed PC1 tests and S9 pair-level count exports
# Outputs  tables/s1_*.tsv[.gz], tables/hox_*.tsv, figures/replicate_checks.pdf
# Working directory  research/R. Rscript 31_panels/section_31l_replicates.R
source("31_panels/panel_intervals.R")
source("shared/precision.R")
library(ggplot2)
library(patchwork)
folder <- "31_panels/tables"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
paper <- file.path(lab, "hic/cool/paper")
s9 <- file.path(paper, "Supplementary/S9_polycomb_trans_network/results")
control <- paste0("ctrl_M", 1:3)
mutant <- paste0("mut_M", 1:3)
artifacts <- read_autosomes(file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed"))
blacklist <- read_autosomes(file.path(paper, "reference/masks/250123blacklist.bed"))
diff_mask <- merge_bed(rbind(artifacts, blacklist))

# 31l.1  Compartment scores and thresholds for S1A through S1C --------------
# This plot uses the smaller blacklist and previously adjusted P values.
# Taking another BH correction after dropping rows would change the test family.
pca_records <- variance <- list()
for (tp in c("adult", "P13")) {
    file <- file.path(folder,"homer",paste0(tp,"_bin_tests.rds"))
    d <- readRDS(file)[valid==TRUE]
    valid <- d[valid == TRUE & is.finite(pc1_ctrl) & is.finite(pc1_mut) & is.finite(p) & chrom %in% autosomes]
    valid[, end := start + 25000L]
    selected <- unmasked(valid, diff_mask)
    stopifnot(nrow(selected)==sum(valid$display),all(selected$display))
    selected[, flip := sign(pc1_ctrl) != sign(pc1_mut)]
    selected[, sig := padj < .05]
    # Keep the nominal diagnostic from the common loader. The actual
    # notebook overwrites the ordinate with adjusted P in 31l2.
    selected[, neglog10p := -log10(pmax(p, 1e-300))]
    selected[, nominal_boundary := max(p[sig])]
    cat(tp, nrow(d), "candidate bins,", nrow(selected), "displayed. Sign and significance\n")
    print(table(selected$flip, selected$sig))
    fwrite(selected[, .(chrom, start, pc1_ctrl, pc1_mut, dPC1, padj, sig, flip, neglog10p, nominal_boundary)],
           file.path(folder, paste0("s1_diff_", tp, ".tsv.gz")), sep = "\t")

    # 31l.2  Recover the missing PCA scores in panels S1D and S1E -------------
    # The earlier stage placed the transform inside a comment. Centre each
    # bin across the six replicates and compute full SVD. Choose the sign
    # that makes the largest absolute loading on each axis positive.
    bins <- readRDS(file.path(folder, paste0(tp, "_compartments.rds")))
    values <- as.matrix(bins[, c(control, mutant), with = FALSE])
    M <- t(values[complete.cases(values), , drop = FALSE])
    centered <- sweep(M, 2, colMeans(M), "-")
    fit <- svd(centered, nu = 2, nv = 2)
    signs <- vapply(1:2, function(k) sign(fit$v[which.max(abs(fit$v[, k])), k]), numeric(1))
    scores <- centered %*% sweep(fit$v, 2, signs, "*")
    explained <- 100 * fit$d[1:2]^2 / sum(fit$d^2)
    pca_records[[tp]] <- data.table(age = tp, sample = c(paste0("WT_M", 1:3), paste0("KO_M", 1:3)),
                                    PC1 = scores[, 1], PC2 = scores[, 2])
    variance[[tp]] <- data.table(tp, PC1_var = explained[1], PC2_var = explained[2])
}
pca <- rbindlist(pca_records)
print(pca)
write_precise(pca, file.path(folder, "s1_pca.tsv"))
write_precise(rbindlist(variance), file.path(folder, "s1_variance.tsv"))

# 31l.3  Score individual libraries and permute six labels for S9 ------------
# A trans pair is an ingredient of a library score, not another animal.
# Complementary assignments give the same absolute difference, so the
# smallest possible two-sided permutation P is 2/20 = .10.
partitions <- combn(1:6, 3)
permutation_test <- function(v) {
    stopifnot(length(v) == 6, all(is.finite(v)))
    contrasts <- apply(partitions, 2, function(i) mean(v[i]) - mean(v[-i]))
    observed <- mean(v[1:3]) - mean(v[4:6])
    extreme <- abs(contrasts) >= abs(observed) - 1e-12
    unique_assignments <- apply(partitions, 2, function(i) 1 %in% i)
    stopifnot(mean(extreme) == mean(extreme[unique_assignments]))
    list(p = mean(extreme), differences = contrasts, extreme = extreme)
}
pair_totals <- comparisons <- permutations <- list()
for (tp in c("P13", "adult")) {
    pairs <- fread(file.path(s9, paste0("hox_replicate_pairs_", tp, "_public.csv")))
    stopifnot(all(pairs$timepoint == tp), all(pairs$chromA != pairs$chromB),
              all(pairs[, uniqueN(libsize_trans), by = replicate]$V1 == 1L))
    for (set in unique(pairs$pair_set)) for (variant in c("n3", "n5", "nfull", "bg3", "bg5")) {
        q <- pairs[pair_set == set]
        d <- q[, .(contacts = sum(get(variant)), depth = libsize_trans[1]), by = .(genotype, replicate)]
        d <- d[match(c(control, mutant), replicate)]
        stopifnot(all(d$genotype == rep(c("WT", "KO"), each = 3)))
        d[, score := contacts * 1e6 / depth]
        x <- d$score[1:3]
        y <- d$score[4:6]
        background <- startsWith(variant, "bg")
        offset <- if (background) 0 else 1e-9
        ratio <- log2(mean(y) / mean(x))
        test <- permutation_test(d$score)
        rounded <- permutation_test(round(d$score, 4))
        historical <- if (background) paste0(set, "_LOCALBG") else set
        id <- data.table(timepoint = tp, pair_set = historical, variant)
        key <- paste(tp, set, variant)
        pair_totals[[key]] <- cbind(id, d)
        comparisons[[key]] <- cbind(id, data.table(wt_counts = sum(d$contacts[1:3]), ko_counts = sum(d$contacts[4:6]),
            wt_score_mean = mean(x), ko_score_mean = mean(y), log2_KO_WT = ratio,
            pct_change = 100 * (2^ratio - 1), t_p = t.test(log2(x + offset), log2(y + offset))$p.value,
            perm_p = test$p, rounded_p = rounded$p, at_floor = test$p == .1,
            separation = min(x) > max(y) || min(y) > max(x)))
        permutations[[key]] <- cbind(id, data.table(assignment = seq_len(ncol(partitions)),
            ctrl_indices = apply(partitions, 2, paste, collapse = ","), difference = test$differences,
            extreme = test$extreme))
    }
}
scores <- rbindlist(pair_totals)
summary <- rbindlist(comparisons)
hox <- summary[pair_set == "HoxHox"]
print(hox[, .(timepoint, variant, log2_KO_WT, t_p, perm_p, rounded_p, at_floor)])
write_precise(scores, file.path(folder, "hox_scores.tsv"))
write_precise(summary, file.path(folder, "hox_tests.tsv"))
write_precise(rbindlist(permutations), file.path(folder, "hox_assignments.tsv"))

# 31l.4  Display the exact probability without the erroneous floor annotation -
# Full cluster remains the primary comparison. The two smaller windows
# measure the same libraries and the same network.
shown <- scores[pair_set == "HoxHox"]
shown[, variant := factor(variant, levels = c("n3", "n5", "nfull"), labels = c("75 kb", "125 kb", "Full cluster"))]
shown[, offset := rep(c(-.08, 0, .08), length.out = .N)]
shown[, x := ifelse(genotype == "WT", 1, 2) + offset]
labels <- hox[, .(timepoint, variant, title = sprintf("P = %.2f%s", perm_p, ifelse(at_floor, " (floor)", "")))]
labels[, variant := factor(variant, levels = c("n3", "n5", "nfull"), labels = c("75 kb", "125 kb", "Full cluster"))]
p <- ggplot(shown, aes(x, score, colour = genotype)) +
    geom_point(size = 2.3) +
    geom_text(data = labels, aes(x = 1.5, y = Inf, label = title), inherit.aes = FALSE, vjust = 1.5, size = 3) +
    scale_x_continuous(breaks = c(1, 2), labels = c("WT", "KO"), limits = c(.5, 2.5)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(.02, .23))) +
    scale_colour_manual(values = c(WT = "#286681", KO = "#b65428"), guide = "none") +
    facet_wrap(vars(timepoint, variant), ncol = 3, scales = "free_y", labeller = label_value) +
    labs(title = "Hox network by library", x = NULL, y = "Contacts per million trans pairs") +
    theme_bw(base_size = 10)
pca_plot <- ggplot(pca, aes(PC1, PC2, label = sample, colour = substr(sample, 1, 2))) +
    geom_point(size = 2) + ggrepel::geom_text_repel(seed = 42, box.padding = .38, max.overlaps = Inf, size = 2.8) +
    facet_wrap(~age, scales = "free") + scale_colour_manual(values = c(WT = "#286681", KO = "#b65428"),
        guide = "none") + scale_y_continuous(expand = expansion(mult = c(.1, .25))) +
    scale_x_continuous(expand = expansion(mult = .15)) +
    labs(title = "PCA of 25 kb PC1 profiles", x = "First score", y = "Second score") + theme_bw(base_size = 10)
ggsave("31_panels/figures/replicate_checks.pdf", pca_plot / p + plot_layout(heights = c(1, 1.7)),
       width = 9.5, height = 8.8)
cat("Saved S1 and S9 tables to", folder, "and figures/replicate_checks.pdf\n")
