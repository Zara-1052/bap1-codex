# 34_regional/section_34b_normalize.R
# How strongly does local nuclear RNA change between adult genotypes?
# Unit  one 25 kb comparison bin, with seven individual libraries per genotype
# Inputs  34a counts and labels, 34g regional grid with at least ten common CpGs
# Outputs  tables/rna_bin_libraries.tsv and tables/rna_bin_logcpm.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34b_normalize.R
suppressPackageStartupMessages({
    library(data.table)
    library(edgeR)
})
setDTthreads(1L)
folder <- "34_regional/tables"
counts <- fread(file.path(folder, "rna_bin_counts.tsv.gz"))
labels <- fread(file.path(folder, "rna_bin_library_map.tsv"))
# Use the independently generated 34g coordinates. No RNA threshold
# enters the definition of the methylation-eligible population.
grid_path <- file.path(folder, "axis25_minimal.tsv.gz")
if (!file.exists(grid_path)) stop("Run 34d–g first to create ",grid_path)
cat("Using coordinates from", grid_path, "\n")
grid <- fread(grid_path, select = c("chrom", "start", "end"))
samples <- labels$te_sample
control <- which(labels$condition == "ctrl")
mutant <- which(labels$condition == "mut")
prior_count <- 2

# 34b.1  Restrict by coordinates before defining each effective library size --
stopifnot(all(labels$age_days[control] == labels$age_days[mutant]), all(labels$sex[control] == labels$sex[mutant]))
idx <- counts[grid, on = .(chrom, start, end), which = TRUE]
if (anyNA(idx)) { print(grid[which(is.na(idx))[1]]); stop("Missing RNA interval") }
stopifnot(!anyDuplicated(idx), length(idx) == nrow(grid))
raw <- as.matrix(counts[idx, ..samples])
stopifnot(all(raw >= 0), all(raw == round(raw)))
cat("Selected", nrow(raw), "of", nrow(counts), "autosomal bins\n")

# 34b.2  Apply TMM to the fixed bin set, then compute per-library log2 CPM ---
# The prior count is handled inside edgeR. A bin with zero fragments still
# contributes to the fixed genomic denominator.
y <- DGEList(raw, group = factor(labels$condition, levels = c("ctrl", "mut")))
normalized <- calcNormFactors(y, method = "TMM")
sizes <- normalized$samples$lib.size
scale <- normalized$samples$norm.factors
libraries <- data.table(sample = samples, stage = "adult", age_days = labels$age_days, sex = labels$sex,
    n_empty = colSums(raw == 0), median = apply(raw, 2, median), assigned_in_analysis = sizes,
    TMM = scale, effective = sizes * scale)
log_cpm <- cpm(normalized, log = TRUE, prior.count = prior_count)
print(libraries)

# 34b.3  Keep the signed mean of age- and sex-matched differences ------------
difference <- rowMeans(log_cpm[, mutant] - log_cpm[, control])
summary <- data.table(control = rowMeans(log_cpm[, control]), mutant = rowMeans(log_cpm[, mutant]),
    avg = rowMeans(log_cpm), difference, counts = rowSums(raw),
    variance = apply(log_cpm[, control], 1L, var) + apply(log_cpm[, mutant], 1L, var))
stopifnot(all(is.finite(as.matrix(summary))))
measurements <- cbind(grid, summary, as.data.table(log_cpm))
print(measurements[which.max(abs(difference))])
fwrite(libraries, file.path(folder, "rna_bin_libraries.tsv"), sep = "\t")
fwrite(measurements, file.path(folder, "rna_bin_logcpm.tsv.gz"), sep = "\t")
cat("Saved TMM factors and local RNA values in", folder, "\n")
