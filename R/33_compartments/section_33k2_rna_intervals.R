# 33_compartments/section_33k2_rna_intervals.R
# How often do positive and nonpositive PC1 genes differ in their RNA response?
# Unit  a TSS-linked gene in a marked transition, resampling chromosomes
# Inputs  33k1 atlas, 32q chromosome resampling scheme
# Outputs  33_compartments/tables/switch_atlas_intervals.tsv and switch_resampling.rds
# Working directory  research/R. Rscript 33_compartments/section_33k2_rna_intervals.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/chromosome_intervals.R")
source("33_compartments/switch_rna.R")
setDTthreads(1L)
out <- "33_compartments/tables"
d <- release_precision(fread(file.path(out, "switch_atlas.tsv")))
chr <- as.integer(sub("^chr", "", d$chrom))
draws <- interval_weights()
calls <- rna_groups(d)

# 33k2.1  Explicitly define both denominators for each comparison ----------
# The matched control-age test asks a narrower question about the genes
# normally declining. Reversal then also requires higher RNA in adult mutants.
decline <- calls$decline
groups <- list(higher = list(d$held, !d$held), still_A = list(d$in_A, !d$in_A),
               higher_decline = list(d$held & decline, !d$held & decline),
               still_A_decline = list(d$in_A & decline, !d$in_A & decline))
endpoints <- list(up = calls$up, down = calls$down, reversal = d$RNA_reversal, logfc = d$adult)
print(d[decline, .(eligible = .N, reversal = sum(RNA_reversal)), by = in_A])

# 33k2.2  Keep the chromosome draws paired across both sides of a contrast
# The first entry in each series is the full-panel value. Fractions range
# from zero to one. The log fold outcome is in log2 RNA units.
rows <- list()
for (name in names(groups)) {
    a <- groups[[name]][[1L]]
    b <- groups[[name]][[2L]]
    stopifnot(!any(a & b))
    for (endpoint in names(endpoints)) {
        x <- endpoints[[endpoint]]
        first <- resampled_mean(x, a, chr, draws)
        second <- resampled_mean(x, b, chr, draws)
        info <- data.table(comparison = name, outcome = endpoint, n_a = sum(a), n_b = sum(b),
                            chr_a = uniqueN(chr[a]), chr_b = uniqueN(chr[b]))
        rows[[paste(name, endpoint)]] <- cbind(info, interval(first, "a_"), interval(second, "b_"),
                                                interval(first - second, "contrast_"))
    }
}
summary <- rbindlist(rows)
print(summary[outcome == "up"])
write_precise(summary, file.path(out, "switch_atlas_intervals.tsv"))
saveRDS(list(genes = d$gene, chr = chr, groups = groups, draws = draws), file.path(out, "switch_resampling.rds"))
cat("Saved chromosome intervals and membership for all four questions in", out, "\n")
