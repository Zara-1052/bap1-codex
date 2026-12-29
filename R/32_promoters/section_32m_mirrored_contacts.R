# 32_promoters/section_32m_mirrored_contacts.R
# Does a promoter contact its own gene body more than an equidistant upstream bin?
# Unit  one eligible gene, distance and contact sample. Aggregate within the gene first.
# Inputs  32g clean, candidate and TSS labels, 32i promoter contacts
# Outputs  32_promoters/tables/orientation_{genes.tsv.gz,summary.tsv,by_sample.tsv},
#          orientation_profiles.rds and orientation_distance_use.rds
# Working directory  research/R. Rscript 32_promoters/section_32m_mirrored_contacts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/quantile_bins.R")
source("32_promoters/promoter_features.R")
setDTthreads(1L)
out <- "32_promoters/tables"
directory <- file.path(out, "contacts")
genes <- readRDS(file.path(out, "annotated_genes.rds"))[primary & gene_clean & length >= 50000L]
bins <- readRDS(file.path(out, "bins.rds"))
settings <- data.table(method = c("ice","vc","raw","ice"), width = c(3L, 3L, 3L, 1L))
offsets <- 4:200
minimum_distances <- 3L
long_gene <- 150000L

# 32m.1  One physical separation, two targets at opposite offsets ----------
# The complete downstream target, including both outer bins when averaging
# a 3 by 3 square, must fit within the same gene. Reverse strand flips the
# direction. A valid distance requires both contacts on all six maps.
mirror_chromosome <- function(ch, method, width) {
    g <- genes[chrom == ch]
    b <- bins[chrom == ch]
    profile <- read_promoter_profiles(directory, "adult", method, width, ch)[g$name, , , drop = FALSE]
    signed <- outer(ifelse(g$strand == "+", 1L, -1L), offsets)
    n <- g$tbin + signed
    m <- g$tbin - signed
    half <- width %/% 2L
    inside <- (n - half) * 5000L >= g$start & (n + 1L + half) * 5000L <= g$end
    get_contact <- function(side, sample) {
        index <- cbind(rep(seq_len(nrow(g)), length(offsets)), as.vector(201L + side))
        matrix(profile[, , sample][index], nrow(g))
    }
    body <- lapply(1:6, function(i) get_contact(signed, i))
    upstream <- lapply(1:6, function(i) get_contact(-signed, i))
    eligible <- inside & is.finite(body[[1]]) & is.finite(upstream[[1]])
    stopifnot(all(n[eligible] >= 0 & m[eligible] >= 0 & n[eligible] < nrow(b) & m[eligible] < nrow(b)))
    quiet <- b$reg_n == 0L & b$prom_n == 0L & b$tss_free
    if (width == 3L) quiet <- quiet & c(FALSE, head(quiet, -1L)) & c(tail(quiet, -1L), FALSE)
    both <- eligible & quiet[pmax(1, pmin(nrow(b), n + 1L))] & quiet[pmax(1, pmin(nrow(b), m + 1L))]
    definitions <- list(all = eligible, quiet = both, quiet_noTSSshare = both & !g$coding_tss_shared)
    cells <- list()
    for (label in names(definitions)) {
        mask <- definitions[[label]]
        count <- rowSums(mask)
        good <- which(count >= minimum_distances)
        # Average over eligible distances, then take the log2 ratio
        # separately in each library. A contact count of zero is observed.
        average <- function(values) {
            vapply(values, function(x) {
                x[!mask] <- 0
                rowSums(x[good, , drop = FALSE]) / count[good]
            }, numeric(length(good)))
        }
        a <- average(body)
        u <- average(upstream)
        ratio <- log2((a + offset) / (u + offset))
        colnames(ratio) <- contact_samples
        pair_effect <- function(x) log2(rowMeans(x[, 4:6]) + offset) - log2(rowMeans(x[, 1:3]) + offset)
        cells[[label]] <- data.table(g[good, .(name, chrom, strand, length, adult_lfc, adult_mean, adult_padj)],
            valid_distances = count[good], definition = label,
            mean_ratio = rowMeans(ratio), mean_inside = rowMeans(a), mean_upstream = rowMeans(u),
            inside_shift = pair_effect(a), outside_shift = pair_effect(u),
            ratio_shift = rowMeans(ratio[, 4:6]) - rowMeans(ratio[, 1:3]), as.data.table(ratio))
    }
    list(cells = rbindlist(cells), eligibility = list(genes = g$name, offsets = offsets, membership = definitions))
}

# 32m.2  Condition on the paired distances, then exchange library labels ---
# Each assignment changes all genes together. These twenty possibilities
# describe a label diagnostic with three versus three Hi-C samples.
allocations <- combn(6L, 3L)
directions <- vapply(seq_len(ncol(allocations)), function(k) {
    ifelse(1:6 %in% allocations[, k], -1/3, 1/3)
}, numeric(6))
records <- activity <- by_sample <- membership <- list()
for (i in seq_len(nrow(settings))) {
    scheme <- settings$method[i]
    width <- settings$width[i]
    id <- paste(scheme, width, sep = "_")
    measured <- lapply(sort(unique(genes$chrom), method = "radix"), mirror_chromosome, method = scheme, width = width)
    d <- rbindlist(lapply(measured, "[[", "cells"))
    records[[id]] <- d
    membership[[id]] <- lapply(measured, "[[", "eligibility")
    if (scheme == "ice" && width == 3L) {
        write_precise(d, file.path(out, "orientation_genes.tsv.gz"))
        write_precise(d, file.path(out, "orientation_genes_10g.tsv.gz"), digits = 10L)
    }
    for (definition in unique(d$definition)) {
        definition_id <- definition
        selected <- d[definition == definition_id]
        groups <- list(all = selected, forward = selected[strand == "+"], reverse = selected[strand == "-"],
                       long = selected[length >= long_gene])
        for (name in names(groups)) {
            g <- groups[[name]]
            residual <- as.matrix(g[, ..contact_samples]) %*% directions
            stopifnot(max(abs(residual[, 1L] - g$ratio_shift)) < 1e-8)
            r <- as.vector(cor(g$adult_lfc, residual, method = "spearman"))
            association <- function(x) cor(x, g$adult_lfc, method = "spearman")
            activity[[paste(id, definition, name)]] <- data.table(scheme, width, definition, cohort = name,
                    genes = nrow(g), offsets = sum(g$valid_distances), median_offsets = median(g$valid_distances),
                    body = mean(g$mean_inside), upstream = mean(g$mean_upstream), mean_log_ratio = mean(g$mean_ratio),
                    prefer_body = sum(g$mean_ratio > 0), rho_expression = cor(g$mean_ratio, g$adult_mean, method = "spearman"),
                    rho_inside = association(g$inside_shift), rho_outside = association(g$outside_shift),
                    rho_change = association(g$ratio_shift), n_ge_of_20 = sum(abs(r) >= abs(r[1]) - 1e-9))
        }
        selected[, quintile := quantile_bins(adult_lfc, 5L, FALSE)]
        by_sample[[paste(id, definition)]] <- rbindlist(lapply(contact_samples, function(s) {
            selected[, .(scheme, width, definition = definition_id, sample = s, n = .N,
                         mean_lfc = mean(adult_lfc), log_ratio = mean(get(s))), by = quintile]
        }))
    }
    cat(id, nrow(d), "gene-by-eligibility observations\n")
}
summary <- rbindlist(activity)
print(summary[scheme == "ice" & width == 3L & cohort == "all"])
write_precise(summary, file.path(out, "orientation_summary.tsv"))
write_precise(rbindlist(by_sample), file.path(out, "orientation_by_sample.tsv"))
saveRDS(records, file.path(out, "orientation_profiles.rds"))
saveRDS(membership, file.path(out, "orientation_distance_use.rds"))
cat("Saved paired distances, individual library ratios and label diagnostics in", out, "\n")
