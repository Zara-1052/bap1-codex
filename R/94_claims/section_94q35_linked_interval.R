# 94_claims/section_94q35_linked_interval.R
# Was the RNA odds ratio estimated for the interval named in the closing review?
# Unit    One tested 1 Mb window, adult gene, family window or H2AK119ub peak
# Inputs  67p genome scan, linked interval assignments and 67l family and map comparisons
# Outputs 94_claims/tables/final/ with the overlap, RNA, peak and family denominators
# From research/R run   Rscript 94_claims/section_94q35_linked_interval.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
snp <- "67_snp_blocks/tables"
regional <- "67_snp_blocks/regional"
scan <- read.delim("67_snp_blocks/genome/ratio/genome_scan_tests.tsv.gz")
masks <- read.delim(file.path(snp, "cre_exclusions.tsv")) %>% filter(chrom == "chr8")
animals <- read.delim(file.path(snp, "animals.tsv"))

# 94q35.1  Significant windows do not span every base of the quoted range
# Use half-open coordinates. A window labelled 71 reaches the 72 Mb edge.
# Distinguish a window absent from the scan from a nonsignificant one.
selected <- filter(scan, fwer_perm < .05)
print(count(selected, chrom))
print(count(animals, genotype, carrier = nonB6_windows > 0))
local <- data.frame(chrom = "chr8", mb = 30:71) %>%
   left_join(scan, by = c("chrom", "mb"), relationship = "one-to-one") %>%
   mutate(tested = !is.na(fwer_perm), called = tested & fwer_perm < .05,
          start = mb * 1e6, end = start + 1e6)
local$included_bp <- 0
for (i in seq_len(nrow(masks))) {
  width <- pmin(local$end, masks$end[i]) - pmax(local$start, masks$start[i])
  local$included_bp <- local$included_bp + pmax(width, 0)
}
print(select(filter(local, !tested | mb >= 69), mb, tested, called, mut_carriers,
             n_mut, ctrl_carriers, n_ctrl, included_bp))
write_precise(local, file.path(out, "linked_windows.tsv"))

# 94q35.2  Separate the historical interval, the later inferred core,
# the larger candidate region and the broad flag proposed for future work.
# The RNA contrasts use a fixed adult fit. The nominal interval concerns
# one boundary at a time. Holm covers only these four alternatives.
spans <- read.delim(file.path(regional, "region_masks.tsv")) %>% rename(start = lo, end = hi)
rna <- read.delim(file.path(regional, "adult_boundary_tests.tsv"))
relevant <- filter(rna, background == "genome", assignment %in% c("midpoint","contained")) %>%
  inner_join(spans, by = "rule", relationship = "many-to-one") %>%
  mutate(nominal = p < .05, after_four = holm_four < .05, fraction_listed = already_flagged / bp)
genes <- read.delim(file.path(regional, "adult_local_genes.tsv"))
added <- genes %>%
  filter(minority_core_midpoint, !initial_core_midpoint) %>%
  select(model, gene_id, gene_symbol, start, end, mid, padj, positive, minority_core_contained)
print(filter(relevant, model == "retained", assignment == "midpoint") %>%
  select(rule, start, end, inside, hits, odds, lo, hi, p, holm_four, already_flagged))
print(filter(added, positive))
write_precise(relevant, file.path(out, "linked_RNA_definitions.tsv"))
write_precise(added, file.path(out, "linked_added_genes.tsv"))

# 94q35.3  More gains per tested peak need not follow local ancestry
# In the original 49–69 Mb core there is just one carrier control.
# Show its fragment density beside the ranges in other controls and
# in mutants. The two geometry versions use the same library totals.
peaks <- read.delim(file.path(regional, "region_results.tsv")) %>%
 filter(assay == "adult_H2AK119ub") %>%
 mutate(gain_fraction_inside = hits / inside, gain_fraction_outside = other_hits / outside)
linked <- read.delim(file.path(snp, "linked_identity.tsv"))
control <- linked %>% filter(grepl("RNAseqLateCtrl6", libraries, fixed = TRUE))
stopifnot(nrow(control) == 1L)
carrier <- strsplit(control$libraries, ",", fixed = TRUE)[[1]]
measurements <- bind_rows(
   previous = read.delim(file.path(snp, "ub_core_peaks.tsv")),
   corrected = read.delim(file.path(snp, "ub_core_peaks_corrected.tsv")), .id = "coordinates") %>%
   mutate(group = if_else(lib %in% carrier, "carrier_control", genotype))
contrasts <- measurements %>% group_by(coordinates, group) %>%
 summarise(n = n(), low = min(up_core49_69_fpm), mean_fpm = mean(up_core49_69_fpm),
           high = max(up_core49_69_fpm), .groups = "drop")
print(select(peaks, rule, hits, inside, gain_fraction_inside, gain_fraction_outside))
print(contrasts)
write_precise(peaks, file.path(out, "linked_peak_support.tsv"))
write_precise(contrasts, file.path(out, "linked_core_library_ranges.tsv"))

# 94q35.4  The map coefficient uses the genome-wide overlap
# of the two measurements. It is not a correlation within chr8.
map <- read.delim(file.path(snp, "ub_map_members.tsv"))
relationship <- function(x, label) {
  x <- filter(x, both)
  data.frame(region = label, windows = nrow(x),
     rho = cor(x$ub, x$dose_mut_minus_ctrl, method = "spearman"),
     rho_unrounded = cor(x$unrounded, x$dose_mut_minus_ctrl, method = "spearman"))
}
correlations <- bind_rows(relationship(map, "all autosomes"),
                          relationship(filter(map, chrom == "chr8"), "chr8"))
print(correlations)
families <- read.delim(file.path(snp, "gene_family_windows.tsv"))
support <- families %>% group_by(family) %>%
  summarise(windows = n(), scored = sum(libs_scored > 0),
    nonB6_observed = sum(frac_colony_libs_nonB6 > 0, na.rm = TRUE),
    tested = sum(!is.na(p_carrier)), nominal = sum(p_carrier < .05, na.rm = TRUE),
    .groups = "drop")
print(support)
write_precise(correlations, file.path(out, "linked_map.tsv"))
write_precise(support, file.path(out, "family_support.tsv"))
cat("Saved the chr8 and genome-wide comparisons in", out, "\n")
