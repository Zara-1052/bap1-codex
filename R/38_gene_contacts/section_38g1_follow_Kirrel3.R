# 38_gene_contacts/section_38g1_follow_Kirrel3.R
# Within Kirrel3, do more active positions lose more 5hmCG?
# Units  a CpG in one DNA library, a 5 kb position, then a matched pool contrast
# Inputs  01 counts and site availability, 38a/c genic labels and bins,
#         38d2 external acetylation, 38f1 expression-qualified gene list
# Outputs  examples/Kirrel3/ tables of sites, pools, ranks and changes,
#          figures/Kirrel3.pdf and its plotted measurements
# Working directory  research/R. Rscript 38_gene_contacts/section_38g1_follow_Kirrel3.R
#
# Kirrel3 was chosen after the contrasts were examined. Change symbol to
# "Ank3" for an example with a different sign for 5hmCG. Neither example
# supplies an independent test of the association in the full population.

source("38_gene_contacts/sites.R")
source("38_gene_contacts/site_means.R")
source("shared/precision.R")
suppressPackageStartupMessages(library(ggplot2))
symbol <- Sys.getenv("GENE_EXAMPLE", "Kirrel3")
output <- file.path("38_gene_contacts/examples", symbol)
figure_dir <- "38_gene_contacts/figures"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, showWarnings = FALSE)
tables <- gene_table_dir
genes <- readRDS(file.path(tables, "genes.rds"))
bins <- readRDS(file.path(tables, "bin_decisions.rds"))
eligible <- readRDS(file.path(tables, "scale_input.rds"))
pool_key <- fread(file.path(tables, "libraries.tsv"))
grid <- readRDS(file.path(tables, "grid.rds"))
triplets <- readRDS(file.path(tables, "opportunities.rds"))
bin_bp <- 5000L

# 38g.1  Identify the gene, then inspect the edges of the 5 kb grid ---------
# row_id stores the identity assigned before testing the adult DNA counts.
# Neither the H2AK119ub direction nor a small DNA P value is required.
gene_row <- genes[name == symbol]
print(gene_row[, .(gene_id, name, row_id, chrom, start, end, strand, tss, eligible, isolated, clean_v2)])
if (nrow(gene_row) != 1L || !gene_row$keep) stop("Choose one measured nonoverlapping coding gene.")
id <- gene_row$row_id
ch <- gene_row$chrom
overlap <- bins[chrom == ch & start < gene_row$end & end > gene_row$start]
rejected <- overlap[seen == FALSE]
print(head(rejected))
positions <- eligible[gene == id, .(chrom, start, gene, ac20, adult_gc, bin_count)]
if (nrow(positions) == 0L) {
    print(fread(file.path(tables, "scale_candidates.tsv.gz"))[gene == id])
    stop("This gene has no sampled positions after the scale filters.")
}
stopifnot(identical(positions$start, overlap[seen == TRUE, start]))
comparisons <- triplets[focal == id | partner == id]
print(head(comparisons))
bin_rows <- unique(c(comparisons$center, comparisons$same, comparisons$other))
stopifnot(all(positions$start %/% bin_bp %in% bin_rows))
fwrite(overlap, file.path(output, "selection.tsv"), sep = "\t")
fwrite(comparisons, file.path(output, "partners.tsv.gz"), sep = "\t")

# 38g.2  Rank positions before looking at DNA -------------------------------
# Use P20 control H3K27ac from Zhao. Earliest bin in input order wins a tie
# for entry into either tail. Keep the middle positions for the gene mean.
n <- nrow(positions)
n_tail <- n %/% 5L
positions[, row_in_gene := .I]
positions[, from_top := rank(-ac20, ties.method = "first")]
positions[, from_bottom := rank(ac20, ties.method = "first")]
positions[, tail := fcase(from_top <= n_tail, "Higher", from_bottom <= n_tail, "Lower", default = "Middle")]
positions[, weight := fcase(tail == "Higher", 1 / n_tail, tail == "Lower", -1 / n_tail, default = 0)]
stopifnot(positions[tail == "Higher", .N] == n_tail, positions[tail == "Lower", .N] == n_tail)
print(positions[, .(bins = .N, lowest_score = min(ac20), highest_score = max(ac20)), by = tail])
print(positions[from_top %in% (n_tail + 0:1) | from_bottom %in% (n_tail + 0:1)])
example_start <- positions[from_top == 1L, start]

# 38g.3  Return to the molecules at every CpG in the chosen gene -------------
# Missing coverage in one library excludes that CpG from all sixteen. Here
# the first column of each matrix corresponds to offset 0 in the sample key.
calls <- common_calls(ch)
in_gene <- calls$ref >= gene_row$start & calls$ref < gene_row$end
reference <- data.table(chrom = ch, pos = calls$ref[in_gene])
reference[, start := pos %/% bin_bp * bin_bp]
site <- read_sites(ch)
reference[, all_fractions := site$common[in_gene]]
reference[, common := pos %in% calls$pos]
reference[, failure := fcase(!all_fractions, "Missing released fraction",
                              !common, "Zero count depth", default = "Measured in every pool")]
reference[, selected_bin := start %in% positions$start]
print(reference[, .N, by = .(failure, selected_bin)])
fwrite(reference, file.path(output, "reference_CpGs.tsv.gz"), sep = "\t")
included <- reference[common & selected_bin]
i <- match(included$pos, calls$pos)
stopifnot(!anyNA(i), identical(colnames(calls$depth), pool_key$sample_id))
raw <- rbindlist(lapply(seq_len(nrow(pool_key)), function(j) {
    records <- cbind(included[, .(chrom, pos, start)], as.data.table(calls$counts[i, j, ]))
    records[, offset := pool_key$offset[j]]
    records[, sample_id := pool_key$sample_id[j]]
    records[, depth := T + C]
    # Read depth weights the estimate at one CpG only. Each CpG receives
    # equal weight in the subsequent mean, regardless of that depth.
    records[, m_pct := float32(100 * M / depth)]
    records[, h_pct := float32(100 * H / depth)]
    records[, t_pct := float32(100 * T / depth)]
    records
}))
print(head(raw[start == example_start & offset == 8L]))
write_precise(raw, file.path(output, "site_counts.tsv.gz"))

# 38g.4  Compute H share from the two bin means -----------------------------
# Averaging site shares would change both the denominator and the treatment
# of unmodified sites. Match the single-precision summation of section 38c.
pool_bins <- rbindlist(lapply(pool_key$offset, function(j) {
    d <- raw[offset == j]
    reduced <- site_means(as.matrix(d[, .(m_pct, h_pct, t_pct)]), d$start)
    data.table(start = reduced$ids, n = reduced$n, offset = j,
        M = reduced$means[, 1], H = reduced$means[, 2], T = reduced$means[, 3])
}))
pool_bins[, S := M + H]
stopifnot(all(pool_bins$S > 0))
pool_bins[, F := 100 * H / S]
pool_bins <- pool_key[pool_bins, on = "offset"]
pool_bins <- positions[pool_bins, on = "start"]
stopifnot(nrow(pool_bins) == n * nrow(pool_key), !anyDuplicated(pool_bins, by = c("start", "offset")))
# Confirm that this direct reconstruction agrees with our grid extraction.
bin_index <- match(pool_bins$start, grid[gene == id, start])
for (mark in c("M", "H", "T")) {
    x <- as.matrix(grid[gene == id, paste0(mark, 0:15), with = FALSE])
    stopifnot(all(x[cbind(bin_index, pool_bins$offset + 1L)] == pool_bins[[mark]]))
}
print(pool_bins[start == example_start, .(offset, sample_id, n, M, H, T, F)])
write_precise(pool_bins, file.path(output, "pool_bins.tsv.gz"))

# 38g.5  Subtract control from mutant, then lower from higher activity --------
# Each of the four adult sex by batch strata supplies one difference. First
# inspect H. The paired change averaged over strata can also be obtained by
# averaging high-minus-low gaps within pools before the mutant contrast.
adult <- pool_bins[stage == "adult"]
control <- adult[condition == "control"]
mutant <- adult[condition == "mutant"]
pair <- mutant[control, on = .(sex, batch, start), which = TRUE]
stopifnot(!anyNA(pair), !anyDuplicated(pair), all(mutant$offset[pair] == control$offset + 4L))
changes <- control[, .(chrom, start, n, ac20, tail, weight, sex, batch, control_id = sample_id)]
changes[, mutant_id := mutant$sample_id[pair]]
changes[, H := mutant$H[pair] - control$H]
print(changes[, .(delta_H = mean(H)), by = .(tail, sex, batch)])
for (mark in c("F", "T", "M", "S")) {
    set(changes, j = mark, value = mutant[[mark]][pair] - control[[mark]])
}
# H = F × S / 100. Split the change before averaging bins or pools.
changes[, amount := S * (mutant$F[pair] + control$F) / 200]
changes[, composition := F * (mutant$S[pair] + control$S) / 200]
stopifnot(max(abs(changes$H - changes$amount - changes$composition)) < 1e-10)
marks <- c("H", "F", "T", "M", "S", "amount", "composition")
contrasts <- changes[, lapply(.SD, function(x) sum(x * weight)), by = .(sex, batch), .SDcols = marks]
summary <- contrasts[, lapply(.SD, mean), .SDcols = marks]
print(contrasts)
print(summary)
write_precise(changes, file.path(output, "adult_by_position.tsv.gz"))
write_precise(contrasts, file.path(output, "adult_pairs.tsv"))
write_precise(summary, file.path(output, "adult_high_minus_low.tsv"))

# 38g.6  Plot the local scores and the three different DNA readouts ----------
# Midpoints preserve any gaps in observed positions. The vertical scales
# differ because one track is signal and the others are percentage points.
profile <- changes[, .(ac20 = ac20[1], H = mean(H), F = mean(F), T = mean(T)),
                   by = .(chrom, start, n, tail)]
plot_data <- melt(profile, id.vars = c("chrom", "start", "n", "tail"),
                  variable.name = "readout", value.name = "value")
plot_data[, midpoint_Mb := (start + bin_bp / 2) / 1e6]
write_precise(plot_data, file.path(output, "profile.tsv"))
labels <- c(ac20 = "P20 control H3K27ac, log2(signal + 0.05)", H = "5hmCG, percentage points",
            F = "5hmCG share among typed modifications, percentage points",
            T = "Total modified CG, percentage points")
p <- ggplot(plot_data, aes(midpoint_Mb, value)) +
    geom_hline(data = data.frame(readout = factor(c("H", "F", "T"), levels = names(labels)), y = 0),
               aes(yintercept = y), colour = "grey55", linewidth = .35) +
    geom_point(aes(colour = tail, shape = tail), size = 1.8) +
    scale_colour_manual(values = c(Higher = "#9D3426", Lower = "#145D8C", Middle = "#878787")) +
    scale_shape_manual(values = c(Higher = 17, Lower = 15, Middle = 16)) +
    facet_wrap(~readout, ncol = 1, scales = "free_y", labeller = as_labeller(labels)) +
    labs(title = paste("Control acetylation and the adult DNA response in", symbol),
         subtitle = paste0(n, " positions of 5 kb each. DNA shows adult mutant minus control, averaged over four pool pairs."),
         x = paste0(ch, " midpoint (Mb, mm10)"), y = NULL, colour = "Local activity", shape = "Local activity") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(hjust = 0))
ggsave(file.path(figure_dir, paste0(symbol, ".pdf")), p, width = 8.5, height = 8.5)
cat("Saved the pool and CpG trail in", output, "and the profile in", figure_dir, "\n")
