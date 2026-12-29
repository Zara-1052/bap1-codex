# 38_gene_contacts/section_38l3_neighbors.R
# Is the same-gene association stronger than similarity to the next gene?
# Unit  a gene with measured arms, or two nearby genes used only once
# Inputs  38l1 gene counts, 03 coding spans and the 10 adult RNA model
# Outputs  tables/association.tsv, neighbor_pairs.tsv, neighbor_ranks.tsv,
#          development.tsv, neighbor_candidates.tsv.gz and neighbor_omissions.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38l3_neighbors.R
#
# Midpoint matching does not fix distance to each CpG. The reflected
# positions in the subsequent comparison address that limitation directly.

source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
direct <- readRDS(file.path(out, "direct_regions.rds"))
coding <- fread("03_regions/tables/genes.tsv.gz")
rna <- fread("10_rna/tables/salmon_adult_adjusted_genes.tsv")[in_model == TRUE]
distance_limit <- 1e6
outcomes <- c("F", "M", "H", "T")
selections <- c("all", "body")

# 38l.7  Match exact transcript versions before comparing RNA and DNA -------
# Each normalized RNA change summarizes different mice than the DNA pools.
# A recovered transcript version at a different span would be a mismatch.
measured_genes <- function(test_name) {
    arms <- same_genes(direct[test == test_name])
    inside <- chemical_changes(paired_fields(arms$inside))
    rest <- chemical_changes(paired_fields(arms$rest))
    annotation <- coding[match(arms$inside$gene_id, gene_id)]
    verified <- rna[match(annotation$gene_id, gene_id)]
    has_rna <- is.finite(verified$log2FoldChange)
    stopifnot(all(annotation$chrom == arms$inside$chrom),
              all(annotation$chrom[has_rna] == verified$chrom[has_rna]),
              all(annotation$start[has_rna] == verified$start[has_rna]),
              all(annotation$end[has_rna] == verified$end[has_rna]))
    annotation[, log2FC := verified$log2FoldChange]
    valid <- complete_values(inside$F) & complete_values(rest$F)
    enough <- arms$inside$min_typed >= 100L & arms$rest$min_typed >= 100L
    sites <- arms$inside$sites >= 25L & arms$rest$sites >= 25L
    list(arms = arms, inside = inside, rest = rest, annotation = annotation,
         masks = list(defined = valid, min100 = enough, sites25 = sites & valid), rna = has_rna)
}

# Compare batches in the opposite arm to avoid sharing a library across
# the two estimates. The covariances below use denominator N.
compare_arms <- function(x, y, rna = NULL) {
    a <- pool_mean(x)
    b <- pool_mean(y)
    if (!is.null(rna)) {
        first <- rho(a, rna)
        second <- rho(b, rna)
        return(c(RNA_inside = first, RNA_rest = second, RNA_rho_difference = first - second,
                 RNA_vs_within_gene_gap = rho(a - b, rna)))
    }
    a1 <- pool_mean(x[, c(1, 3)])
    a2 <- pool_mean(x[, c(2, 4)])
    b1 <- pool_mean(y[, c(1, 3)])
    b2 <- pool_mean(y[, c(2, 4)])
    covariance <- function(u, v) mean((u - mean(u)) * (v - mean(v)))
    c(inside_rest_all = rho(a, b), inside_rest_B1_B2 = rho(a1, b2), inside_rest_B2_B1 = rho(a2, b1),
      inside_B1_B2 = rho(a1, a2), rest_B1_B2 = rho(b1, b2),
      cov_inside = covariance(a1, a2), cov_rest = covariance(b1, b2),
      cov_shared = (covariance(a1, b2) + covariance(a2, b1)) / 2)
}

# 38l.8  Construct nonrepeating pairs by shortest midpoint distance ----------
# Use row order in the sorted gene table to break ties. A rejected pair
# records how many shorter or tied pairs were considered before it.
pair_genes <- function(genes, eligible) {
    midpoint <- (genes$start + genes$end) / 2
    options <- list()
    for (ch in autosomes) {
        index <- which(eligible & genes$chrom == ch)
        sorted <- index[order(midpoint[index])]
        pos <- midpoint[sorted]
        last <- findInterval(pos + distance_limit, pos)
        n <- last - seq_along(last)
        if (sum(n) == 0L) next
        i <- rep(seq_along(n), n)
        j <- i + sequence(n)
        options[[ch]] <- data.table(chrom = ch, mid_dist = pos[j] - pos[i], left = sorted[i], right = sorted[j])
    }
    choices <- rbindlist(options)[order(mid_dist, left, right, chrom)]
    keep <- logical(nrow(choices))
    used <- logical(nrow(genes))
    for (i in seq_len(nrow(choices))) {
        rows <- c(choices$left[i], choices$right[i])
        if (any(used[rows])) next
        used[rows] <- TRUE
        keep[i] <- TRUE
    }
    choices[, kept := keep]
    choices[, priority := .I]
    choices[, left_id := genes$gene_id[left]]
    choices[, right_id := genes$gene_id[right]]
    accepted <- choices[kept == TRUE]
    stopifnot(!anyDuplicated(c(accepted$left, accepted$right)), min(accepted$mid_dist) > 0,
              max(accepted$mid_dist) <= distance_limit,
              all(genes$end[accepted$left] <= genes$start[accepted$right]))
    choices
}
same_or_swapped <- function(x, y, pairs) {
    i <- c(pairs$left, pairs$right)
    j <- c(pairs$right, pairs$left)
    same <- rho(x[i], y[i])
    swapped <- rho(x[i], y[j])
    paired <- rho(x[pairs$left] - x[pairs$right], y[pairs$left] - y[pairs$right])
    c(same = same, swapped = swapped, excess = same - swapped, within_pair = paired)
}
# Return one row per genomic omission. Recompute ranks at each omission
# while preserving the original set of paired genes.
omission_matrix <- function(calculate, chrom) {
    estimated <- c(list(calculate(rep(TRUE, length(chrom)))),
                   lapply(autosomes, function(ch) calculate(chrom != ch)))
    do.call(rbind, estimated)
}
summaries <- associations <- omissions <- matched <- candidates <- list()
for (test in selections) {
    z <- measured_genes(test)
    ann <- z$annotation
    print(head(ann[!z$rna, .(chrom, gene_id, name)]))
    for (subset in names(z$masks)) for (mark in outcomes) for (model in c("DNA", "RNA")) {
        use <- z$masks[[subset]] & (model == "DNA" | z$rna)
        x <- z$inside[[mark]][use, ]
        y <- z$rest[[mark]][use, ]
        logfc <- ann$log2FC[use]
        evaluate <- function(keep) compare_arms(x[keep, ], y[keep, ], if (model == "RNA") logfc[keep] else NULL)
        values <- omission_matrix(evaluate, ann$chrom[use])
        ci <- apply(values, 2, genomic_interval)
        key <- paste(test, subset, mark, model)
        omissions[[key]] <- values
        associations[[key]] <- data.table(test, subset, n = sum(use), metric = mark, comparison = colnames(ci),
            estimate = ci[1, ], genome_lower = ci[2, ], genome_upper = ci[3, ])
    }

    # 38l.9  Compare the same arms with one side exchanged across a pair ------
    # Select all genes with a defined share, then separately require RNA.
    for (subset in c("defined", "RNA")) {
        include <- z$masks$defined & (subset == "defined" | z$rna)
        choices <- pair_genes(ann, include)
        pairs <- choices[kept == TRUE]
        key <- paste(test, subset)
        candidates[[key]] <- cbind(test = test, subset = subset, choices)
        matched[[key]] <- pairs[, .(chrom, mid_dist, test, subset, left_id, right_id)]
        cat(test, subset, nrow(pairs), "pairs, median separation", median(pairs$mid_dist) / 1000, "kb\n")
        for (mark in outcomes) {
            x <- z$inside[[mark]]
            y <- z$rest[[mark]]
            contrasts <- if (subset == "RNA") {
                list(RNA_inside = list(ann$log2FC, pool_mean(x)), RNA_rest = list(ann$log2FC, pool_mean(y)))
            } else {
                list(B1_inside_B2_rest = list(pool_mean(x[, c(1, 3)]), pool_mean(y[, c(2, 4)])),
                     B2_inside_B1_rest = list(pool_mean(x[, c(2, 4)]), pool_mean(y[, c(1, 3)])))
            }
            for (name in names(contrasts)) {
                input <- contrasts[[name]]
                evaluate <- function(keep) same_or_swapped(input[[1]], input[[2]], pairs[keep])
                values <- omission_matrix(evaluate, pairs$chrom)
                ci <- apply(values, 2, genomic_interval)
                row_id <- paste(key, mark, name)
                omissions[[row_id]] <- values
                summaries[[row_id]] <- data.table(test, subset, n_genes = sum(include), n_pairs = nrow(pairs),
                    median_kb = median(pairs$mid_dist) / 1000, metric = mark, comparison = name, measure = colnames(ci),
                    estimate = ci[1, ], genome_lo = ci[2, ], genome_hi = ci[3, ])
            }
        }
    }
}
write_precise(rbindlist(associations), file.path(out, "association.tsv"))
write_precise(rbindlist(matched), file.path(out, "neighbor_pairs.tsv"))
write_precise(rbindlist(candidates), file.path(out, "neighbor_candidates.tsv.gz"))
write_precise(rbindlist(summaries), file.path(out, "neighbor_ranks.tsv"))
saveRDS(omissions, file.path(out, "neighbor_omissions.rds"))
print(rbindlist(summaries)[metric == "F" & test == "all"])

# 38l.10  How much was already present at P12? -------------------------------
# This historical review used four sex-by-suffix P12 contrasts, distinct
# from the sex-adjusted P12 model in 38g. The labels do not pair animals
# across ages. Age differences can include a processing-series interaction.
age_results <- list()
for (test_name in selections) {
    arms <- same_genes(direct[test == test_name])
    for (mark in c("M", "H", "T")) {
        comparisons <- function(prefix) {
            x <- chemical_changes(paired_fields(arms$inside, prefix))[[mark]]
            y <- chemical_changes(paired_fields(arms$rest, prefix))[[mark]]
            list(inside = x, rest = y, difference = x - y)
        }
        p12 <- comparisons("P")
        adult <- comparisons("")
        for (where in names(p12)) {
            a <- p12[[where]]
            b <- adult[[where]]
            early <- colMeans(a)
            later <- colMeans(b)
            v <- var(early) / 4
            w <- var(later) / 4
            nu <- (v + w)^2 / (v^2 / 3 + w^2 / 3)
            estimates <- list(P12 = pool_mean(a), adult = pool_mean(b), interaction = pool_mean(b) - pool_mean(a))
            for (age in names(estimates)) {
                df <- if (age == "interaction") nu else 3
                sample <- switch(age, P12 = early, adult = later, interaction = later - early)
                variance <- switch(age, P12 = v, adult = w, interaction = v + w)
                half <- qt(.975, df) * sqrt(variance)
                ci <- genome_mean(estimates[[age]], arms$inside$chrom)
                record <- data.table(test = test_name, n = nrow(a), metric = mark, where, stage = age,
                    pool_lo = mean(sample) - half, pool_hi = mean(sample) + half, pool_df = df,
                    mean = ci[1], ge_lo = ci[2], ge_hi = ci[3])
                if (age != "interaction") record[, c("F1", "F2", "M1", "M2") := as.list(sample)]
                age_results[[paste(test_name, mark, where, age)]] <- record
            }
        }
    }
}
ages <- rbindlist(age_results, fill = TRUE)
print(ages[where == "difference" & metric == "H"])
write_precise(ages, file.path(out, "development.tsv"))
cat("Saved neighboring-gene and age comparisons in", out, "\n")
