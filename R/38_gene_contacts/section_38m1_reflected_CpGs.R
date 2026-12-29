# 38_gene_contacts/section_38m1_reflected_CpGs.R
# Can one compare a gain peak with two equally distant gene bodies?
# Unit  a peak with focal and neighboring genes and reciprocal CpG matches
# Inputs  38a genic CpGs, 38l1 direct arms and spans, 10 nuclear RNA measurements
# Outputs  tables/mirror_{regions.rds,anchors.tsv.gz,pairs.tsv.gz,support.tsv,
#          candidates.tsv.gz}
# Working directory  research/R. Rscript 38_gene_contacts/section_38m1_reflected_CpGs.R
#
# This comparison was motivated by the nearby-gene exchange. The distances
# are now matched individually to within 100 bp. Hi-C is not yet involved.

source("38_gene_contacts/review_changes.R")
source("38_gene_contacts/mirror_sites.R")
out <- gene_table_dir
spans <- readRDS(file.path(out, "reviewed_spans.rds"))
genes <- spans$genes[keep == TRUE]
peaks <- spans$peaks[keep == TRUE & Annotation == "K119ub_Up"]
direct <- readRDS(file.path(out, "direct_regions.rds"))[test == "all"]
rna <- "10_rna/tables"
model <- fread(file.path(rna, "salmon_adult_adjusted_genes.tsv"))
samples <- fread(file.path(rna, "public_rnaseq_biology.tsv"))
expression <- fread(file.path(rna, "salmon_all_gene_tpm.tsv"))
minimum_sites <- 10L
radii <- c(5000L, 500000L)
matching_error <- 100L

# 38m.1  Only the focal gene needs both arms of the primary comparison ------
# The first expression match is by exact gene version. Unavailable RNA
# does not exclude a gene pair from the unadjusted comparison.
eligible <- unique(direct$gene)
controls <- samples[stage == "adult" & condition == "ctrl", accession]
stopifnot(length(controls) == 7L, !anyDuplicated(genes$gene_id),
          !anyDuplicated(expression$gene_id), !anyDuplicated(model$gene_id))
mean_tpm <- rowMeans(expression[, ..controls])
genes[, log2tpm := log2(1 + mean_tpm[match(gene_id, expression$gene_id)])]
fitted <- model[in_model == TRUE]
genes[, rna := fitted$log2FoldChange[match(gene_id, fitted$gene_id)]]
cat(length(eligible), "eligible focal genes and", nrow(genes), "possible comparison genes\n")
print(head(genes[is.na(log2tpm), .(gene_id, name, chrom, start, end)]))

# 38m.2  Check the earlier arm estimates before using their sites -----------
# Recover direct double means from the stored site percentages. Float32
# rounding at a site can account for a few millionths of a point.
compare_site_arms <- function(site, earlier) {
    adult <- unlist(lapply(c("M", "H", "T"), paste0, 8:15))
    errors <- list()
    for (arm_name in c("inside", "rest")) {
        measured <- earlier[arm == arm_name]
        rows <- site$Up == (arm_name == "inside") & site$gene %in% measured$gene
        g <- site$gene[rows]
        x <- rowsum(as.matrix(site[rows, ..adult]), g)
        n <- rowsum(rep(1, length(g)), g)
        j <- match(measured$gene, as.integer(rownames(x)))
        reference <- do.call(cbind, paired_fields(measured))
        means <- x[j, ] / n[j]
        stopifnot(all(n[j] == measured$sites), all(abs(means - reference) <= 5e-6 + 1e-7 * abs(reference)))
        errors[[arm_name]] <- data.table(gene = measured$gene, arm = arm_name,
            n = measured$sites, max_abs = apply(abs(means - reference), 1, max))
    }
    rbindlist(errors)
}

# 38m.3  Use the same matched positions for all sixteen libraries ------------
# site_means are computed here in double precision on the archived float32
# percentages. The next section recomputes them directly from integer counts.
summarize_mirrors <- function(chosen, sites, genes) {
    fields_out <- c("chrom", "peak", "start", "end", "focal", "other", "center", "score", "n_pairs", "n_anchor")
    records <- chosen[, ..fields_out]
    coordinates <- sites$pos
    errors <- Map(function(x, y, center) abs(abs(coordinates[x] - center) - abs(coordinates[y] - center)),
                  chosen$same, chosen$neighbor, chosen$center)
    records[, max_error := vapply(errors, max, numeric(1))]
    records[, mean_error := vapply(errors, mean, numeric(1))]
    records[, mean_radius := vapply(seq_len(.N), function(i)
        mean(abs(coordinates[c(chosen$same[[i]], chosen$neighbor[[i]])] - chosen$center[i])), numeric(1))]
    for (role in c("focal", "other")) {
        annotation <- genes[match(chosen[[role]], row_id)]
        stopifnot(all(annotation$chrom == chosen$chrom))
        for (column in c("gene_id", "name", "start", "end", "strand", "log2tpm", "rna")) {
            set(records, j = paste0(role, "_", column), value = annotation[[column]])
        }
    }
    for (arm in c("anchor", "same", "neighbor")) {
        positions <- chosen[[arm]]
        idx <- unlist(positions, use.names = FALSE)
        groups <- rep(seq_along(positions), lengths(positions))
        n <- lengths(positions)
        stopifnot(all(sites$Up[idx] == (arm == "anchor")))
        if (arm != "anchor") stopifnot(min(sites$dist[idx]) > 2000L)
        values <- as.matrix(sites[idx, ..fields])
        means <- rowsum(values, groups) / n
        set(records, j = paste0(arm, "_tss_bp"), value = as.numeric(rowsum(sites$dist[idx] * 1.0, groups)) / n)
        set(records, j = paste0(arm, "_atac"), value = as.numeric(rowsum(as.numeric(sites$active[idx]), groups)) / n)
        for (key in fields) set(records, j = paste0(arm, "_", key), value = means[, key])
    }
    records
}
records <- mirror_pairs <- anchors <- support <- candidates <- direct_checks <- list()
for (ch in autosomes) {
    site <- read_genic(ch)
    direct_checks[[ch]] <- compare_site_arms(site, direct[chrom == ch])
    offered <- candidate_peaks(site, genes[chrom == ch], peaks[chrom == ch], eligible,
                                minimum_sites, radii[1], radii[2], matching_error)
    ranked <- select_mirrors(offered$rows)
    chosen <- ranked[kept == TRUE]
    candidates[[ch]] <- ranked[, !c("anchor", "same", "neighbor")]
    positions <- unlist(c(chosen$anchor, chosen$same, chosen$neighbor), use.names = FALSE)
    stopifnot(!anyDuplicated(positions))
    anchor <- unlist(chosen$anchor, use.names = FALSE)
    same <- unlist(chosen$same, use.names = FALSE)
    other <- unlist(chosen$neighbor, use.names = FALSE)
    anchors[[ch]] <- data.table(chrom = ch, peak = rep(chosen$peak, chosen$n_anchor), anchor = site$pos[anchor])
    mirror_pairs[[ch]] <- data.table(chrom = ch, peak = rep(chosen$peak, chosen$n_pairs),
                                    same = site$pos[same], neighbor = site$pos[other])
    records[[ch]] <- summarize_mirrors(chosen, site, genes)
    support[[ch]] <- data.table(chrom = ch, possible_anchors = offered$n, candidates = nrow(ranked),
                               selected = nrow(chosen), site_pairs = sum(chosen$n_pairs))
    print(support[[ch]])
}
regions <- rbindlist(records)[order(chrom, start)]
stopifnot(!anyDuplicated(c(regions$focal, regions$other)), !anyDuplicated(regions$peak),
          max(regions$max_error) <= matching_error + 1e-7)
print(regions[1, .(chrom, center, focal_name, other_name, n_anchor, n_pairs, mean_error)])
saveRDS(regions, file.path(out, "mirror_regions.rds"))
fwrite(rbindlist(mirror_pairs), file.path(out, "mirror_pairs.tsv.gz"), sep = "\t")
fwrite(rbindlist(anchors), file.path(out, "mirror_anchors.tsv.gz"), sep = "\t")
fwrite(rbindlist(support), file.path(out, "mirror_support.tsv"), sep = "\t")
write_precise(rbindlist(candidates), file.path(out, "mirror_candidates.tsv.gz"))
write_precise(rbindlist(direct_checks), file.path(out, "mirror_arm_checks.tsv.gz"))
cat("Saved", nrow(regions), "disjoint peak comparisons in", out, "\n")
