# 95_lab_review/section_95lr03_gene_populations.R
# How do a preselected gene list and an explicit measurement requirement
# change the apparent association between GST and DNA modification?
# Unit: a gene, using the eligibility rule specific to each comparison.
# Inputs: 65ge02 master table, 65ge03 joint symbols and 65ge09 local peaks.
# Outputs: tables/gst_versions.tsv, local_chromosomes.tsv.
# Working directory: research/R
# Rscript 95_lab_review/section_95lr03_gene_populations.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
folder <- "65_gst_exposure/tables"
out <- "95_lab_review/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
data.table::setDTthreads(2L)
master <- data.table::fread(file.path(folder, "old_genes.tsv.gz"), data.table = FALSE)
nearest <- readRDS(file.path(folder, "joint_symbols.rds"))
local <- data.table::fread(file.path(folder, "gst_genes.tsv.gz"), data.table = FALSE)

# 1. The inherited list treated a missing gain call as a negative. Some
# genes never entered that GST subset. Read the exclusions alongside the
# original odds ratio, conditional on the margins in Fisher's exact test.
print(with(master, table(available, up, coordinated)))
print(head(subset(master, !available & coordinated)))
joint_cells <- function(gain, joint) {
    stopifnot(length(gain) == length(joint), !anyNA(gain), !anyNA(joint))
    data.frame(gain_hits = sum(gain & joint), gains = sum(gain),
               other_hits = sum(!gain & joint), others = sum(!gain))
}
historical <- with(master, joint_cells(up, coordinated))
historical$odds <- with(master, unname(fisher.test(table(coordinated, up))$estimate))
print(historical)

# 2. Requiring a joint symbol and selecting the nearest assigned GST
# peak changes both exposure and eligibility. See 65ge03 for ties.
observed <- with(nearest, joint_cells(GST_nearest_gain, cg_coordination))
# The original conditional solver used finer precision here. Compare
# the base R solver on the identical table before using the 65ge05 rule.
default_odds <- with(nearest, unname(fisher.test(table(GST_nearest_gain, cg_coordination))$estimate))
observed$odds <- with(observed, unname(retained_odds(gain_hits, gains - gain_hits, other_hits,
                                      others - other_hits, conditional = TRUE)[1]))
print(c(default_odds = default_odds, conditional_root = observed$odds))
print(observed)
cat(sum(!master$gene %in% nearest$gene), "master labels absent in joint symbols\n")

# 3. A local gain must overlap the restored DNA interval. In this row the
# joint outcome requires both pool-level calls. The ratio is the ordinary
# cross-product, with chromosome exclusions for uncertainty.
stopifnot(all(local$n_local_clean > 0), !anyDuplicated(local$gene))
local_cells <- function(omitted) {
    d <- local[local$chrom != omitted, ]
    cells <- with(d, joint_cells(gain_local_new, new_joint))
    cells$odds <- with(cells, gain_hits * (others - other_hits) / ((gains - gain_hits) * other_hits))
    data.frame(omitted, cells)
}
chromosomes <- paste0("chr", 1:19)
stopifnot(setequal(local$chrom, chromosomes))
by_chromosome <- do.call(rbind, lapply(c("none", chromosomes), local_cells))
print(head(by_chromosome, 3))
deletions <- log(by_chromosome$odds[-1])
se <- sqrt(18 / 19 * sum((deletions - mean(deletions))^2))
width <- qt(.975, df = 18) * se
all_genes <- by_chromosome[1, names(historical)]
versions <- data.frame(definition = c("historical", "nearest", "local"),
    estimator = c("conditional", "conditional", "sample"),
    rbind(historical, observed, all_genes),
    genomic_lo = c(NA, NA, all_genes$odds * exp(-width)),
    genomic_hi = c(NA, NA, all_genes$odds * exp(width)))
print(versions)
write_precise(by_chromosome, file.path(out, "local_chromosomes.tsv"))
write_precise(versions, file.path(out, "gst_versions.tsv"))
cat("Saved three gene populations and the local chromosome omissions in", out, "\n")
