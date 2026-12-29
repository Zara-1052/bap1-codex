# 36_architecture/section_36m4_chromosome_seven.R
# Does chromosome 7 preferentially contact the five highlighted partners?
# Unit  an unordered autosome pair in each raw map
# Inputs  36a–b and 36k1 maps with 36c1 eligibility
# Outputs  36_architecture/tables/{hub_values.tsv,hub_summary.tsv,hub_effects.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36m4_chromosome_seven.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/partner_fit.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "reference.rds"))
lab <- fread(file.path(out, "libraries.tsv"))$id
other <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
labels <- c(external_maps, lab, other)
partners <- c(4L,5L,11L,17L,19L)

# 36m4.1  Fit one expected value per autosome pair ------------------------
# Sum contacts over the endpoints first. This differs from averaging
# regional O/E. Fit the 171 trans pairs with a single shared stratum.
i <- rep(1:18, 18:1)
j <- sequence(18:1, from = 2:19)
incident <- i == 7L | j == 7L
hub <- (i == 7L & j %in% partners) | (j == 7L & i %in% partners)
stopifnot(sum(hub) == 5L)
measurements <- summaries <- list()
for (id in labels) {
    map <- unpack_map(contact_counts(id), nrow(grid))
    for (label in c("common","all")) {
        included <- if (label == "common") grid$valid else grid$aut
        code <- match(grid$chrom[included], paste0("chr",1:19))
        first <- rowsum(map[included, included], code, reorder = TRUE)
        matrix <- t(rowsum(t(first), code, reorder = TRUE))
        counts <- matrix[cbind(i, j)]
        fit <- fit_contacts(i, j, rep(1L, length(i)), counts, 19L)
        log2_OE <- log2(1 + fit$score)
        measurements[[length(measurements)+1L]] <- data.table(sample = id, mask = label, c1 = i, c2 = j,
                  counts, log2_OE, hub)
        summaries[[length(summaries)+1L]] <- data.table(sample = id, mask = label,
                  mean = mean(log2_OE[hub]), fraction = sum(counts[hub]) / sum(counts[incident]),
                  diff = mean(log2_OE[hub]) - mean(log2_OE[incident & !hub]))
    }
    cat(id, "summed over all 171 autosome pairs in two masks\n")
}

# 36m4.2  Compare assignment, mean preference and share --------------------
# Each primary summary gives one value per library. B6 and F1 are
# external developmental contrasts, measured without a genotype label.
summary <- rbindlist(summaries)
effects <- list()
for (label in c("all","common")) for (metric in c("mean","fraction","diff")) {
    rows <- summary[mask == label]
    values <- setNames(rows[[metric]], rows$sample)
    y <- values[lab]
    fit <- library_intervals(split(y, rep(1:4, each = 3)))
    p <- assignment_fractions(y)
    fit[, `:=`(perm = as.numeric(p[contrast]), normal = as.numeric(values["B56"] - values["B14"]),
             hybrid = as.numeric(values["F56"] - values["F14"]))]
    chd <- welch_contrast(split(values[other], rep(1:2, each = 3)), c(-1,1))
    chd[, contrast := "Chd4"]
    effects[[length(effects) + 1L]] <- cbind(mask = label, score = metric, rbind(fit, chd, fill = TRUE))
}
results <- rbindlist(effects)
print(results[score == "mean" & mask == "all", .(contrast, estimate, lo, hi, normal, hybrid)])
write_precise(rbindlist(measurements), file.path(out,"hub_values.tsv"))
write_precise(summary, file.path(out,"hub_summary.tsv"))
write_precise(results, file.path(out,"hub_effects.tsv"))
cat("Saved chromosome 7 scores and all partner values in", out, "\n")
