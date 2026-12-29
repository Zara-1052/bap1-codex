# 94_claims/section_94q34_label_evidence.R
# How many labels were resolved, and how many July libraries share a donor?
# Unit    One library or one pool per assay, and one pair of distinct assays
# Inputs  90n DNA/Hi-C/RNA labels, 63i and 63i2 chromatin labels, 67 and 92q markers
# Outputs 94_claims/tables/final/ with the two denominators and July evidence
# From research/R run   Rscript 94_claims/section_94q34_label_evidence.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dna <- "90_genotype/tables"
marks <- "63_chromatin_identity"
strain <- "67_snp_blocks/tables"
footprint <- "92_provenance/tables/markers"
labels <- read.delim(file.path(dna, "label_evidence.tsv"))
first <- read.delim(file.path(marks, "historical/genotype_chromatin.tsv"))
revised <- read.delim(file.path(marks, "corrected/genotype_chromatin.tsv"))

# 94q34.1  The DNA and RNA review included 68 measurements
# A row may be too sparse for a call or consistent with two genotypes.
# Trace who was actually included in the second assessment by its
# declared scope. The same library name can occur in more than one assay.
scope <- labels %>%
  transmute(assay, stage, library, label, n_mice, call,
    rechecked = assay %in% c("evoC_CG", "deep_EMseq_CH_features", "HiC") |
      (assay == "nuclear_RNA" & stage == "adult"))
stopifnot(!anyDuplicated(scope[c("assay", "stage", "library")]))
totals <- scope %>% group_by(rechecked) %>%
   summarise(measurements = n(), consistent = sum(call == "consistent"),
             imprecise = sum(call == "consistent_low_precision"),
             sparse = sum(call == "sparse"), discordant = sum(call == "discordant"), .groups = "drop")
stopifnot(with(totals, all(consistent + imprecise + sparse + discordant == measurements)))
print(totals)
print(filter(scope, call != "consistent"))
write_precise(scope, file.path(out, "label_scope.tsv"))
write_precise(totals, file.path(out, "label_summary.tsv"))

# 94q34.2  A Cre-positive animal need not carry a deleted Bap1 allele
# Compare labels before and after using the recorded control genotype
# in the Bap1 reference. Keep the animal outside the Cre-negative set.
# A separate revision for the unknown-tissue H3K27ac preparation also
# appears in the later table. That revision did not depend on Ctrl3.
by_library <- first %>% select(library, mark, stage, label, earlier = verdict) %>%
   full_join(select(revised, library, mark, stage, label, recorded = verdict),
             by = c("library", "mark", "stage", "label"), relationship = "one-to-one") %>%
   mutate(changed = earlier != recorded,
          revision = case_when(!changed ~ "same",
                  mark == "H2AK119ub" ~ "recorded control",
                  TRUE ~ "separate tissue qualification"))
if (anyNA(by_library$changed)) {
  print(filter(by_library, is.na(changed)))
  stop("The two chromatin screens include different libraries")
}
print(filter(by_library, changed | recorded == "MISMATCH_corroborated"))
print(count(by_library, earlier, recorded))
write_precise(by_library, file.path(out, "chromatin_labels.tsv"))

# 94q34.3  Which assays identify the July control genetically?
# For this question the other control from July is the relevant
# alternative, so retain all possible RNA versus H2AK119ub comparisons.
libraries <- read.delim(file.path(strain, "libraries.tsv"))
pairs <- read.delim(file.path(strain, "pairwise_concordance.tsv"))
july <- filter(libraries, collection_date == "2024-07-25", genotype == "ctrl")
linked <- filter(pairs, lib1 %in% july$lib[july$assay == "H2AK119ub"],
                 lib2 %in% july$lib[july$assay == "RNA"])
matches <- filter(linked, genetic_match)
stopifnot(nrow(linked) == prod(as.numeric(table(july$assay))),
          setequal(matches$lib1, july$lib[july$assay == "H2AK119ub"]),
          setequal(matches$lib2, july$lib[july$assay == "RNA"]),
          !anyDuplicated(matches$lib1), !anyDuplicated(matches$lib2))
print(select(linked, lib1, lib2, nonB6_either, dose_discordant, metadata_compatible, genetic_match))
write_precise(linked, file.path(out, "July_genetic_evidence.tsv"))

# Independently check the library labels. The chromatin log whose
# input count is closest in log space to the public spot total is a
# plausible candidate. An exact H2A.Z BAM pair count links a file to
# its alignment log. Neither operation is a genetic identity test.
lab <- read.delim(file.path(footprint, "july_pairing.tsv"))
logs <- lab %>% group_by(public_name) %>%
  mutate(distance = abs(log2(input / spots)), closest = distance == min(distance),
         first_control = grepl("ctrl-1", file, fixed = TRUE),
         in_SNP_panel = public_name %in% libraries$lib) %>%
  ungroup()
z <- read.delim(file.path(footprint, "z_pairing.tsv")) %>%
  filter(grepl("^240725", file))
stopifnot(nrow(z) == 1L, z$replicate == 1L, z$paired_inputs * 2 == z$indexed_records)
print(select(filter(logs, closest), public_name, input, spots, first_control, in_SNP_panel))
print(select(z, bam, paired_inputs, file))
write_precise(logs, file.path(out, "July_alignment_logs.tsv"))

# Cre-associated coverage and expression corroborate a marker, not
# the donor identity. Compare each footprint with its own assay only.
fragment <- read.delim(file.path(footprint, "overlaps.tsv")) %>%
  filter(filter == "q30u", assay %in% c("H2AK119ubLate", "H3K27me3Late")) %>%
  transmute(library = public_name, assay, group, unit = "unique fragment midpoint", fp, bg, ratio)
z_read <- read.delim(file.path(footprint, "bam_counts.tsv")) %>% filter(assay == "H2AZ") %>%
  transmute(library = bam, assay, group = case_when(genotype == "mut" ~ "mut",
       replicate == z$replicate ~ "flagged", TRUE ~ "other_ctrl"),
       unit = "laboratory BAM reads", fp, bg, ratio = fp_ratio)
support <- bind_rows(fragment, z_read) %>%
  mutate(in_SNP_panel = library %in% libraries$lib)
ranges <- support %>% group_by(assay, group, unit) %>%
  summarise(libraries = n(), low = min(ratio), high = max(ratio), .groups = "drop")
cre <- read.delim(file.path(dna, "cre_libraries.tsv"))
print(ranges)
print(filter(cre, library %in% matches$lib2))
write_precise(support, file.path(out, "July_markers.tsv"))
write_precise(ranges, file.path(out, "July_marker_ranges.tsv"))

# 94q34.4  Compare the three different ATAC mixture indicators
# Read-one depth around Atoh1, unmapped reads containing a Cre motif,
# and the proportion of intermediate non-B6 windows have separate
# denominators. A relative signal cannot identify a cellular fraction.
atac <- read.delim(file.path(marks, "tables/atac_markers.tsv"))
cre_reads <- read.delim(file.path(strain, "cre_recount.tsv"))
mixture <- read.delim(file.path(strain, "atac_mixture_summary.tsv"))
measured <- atac %>%
  transmute(library, lib = sub("_", "", library, fixed = TRUE), atoh1_in, atoh1_bg,
            atoh1_ratio, group = case_when(library == "ATAC_mut1" ~ "mut1",
               grepl("ctrl", library) ~ "controls", TRUE ~ "other_mutants")) %>%
  inner_join(select(cre_reads, lib, cre_unmapped, autosomal_mapped), by = "lib", relationship = "one-to-one") %>%
  inner_join(select(mixture, lib, windows, b6, intermediate_0p1_0p7), by = "lib", relationship = "one-to-one") %>%
  mutate(cre_per_million = 1e6 * cre_unmapped / autosomal_mapped,
         relative_cre = cre_per_million / median(cre_per_million[group == "other_mutants"]),
         intermediate = intermediate_0p1_0p7 / (windows - b6))
stopifnot(nrow(measured) == nrow(atac))
print(measured %>% group_by(group) %>% summarise(across(c(atoh1_ratio, relative_cre, intermediate),
                   list(low = min, high = max))))
write_precise(measured, file.path(out, "ATAC_mixture_markers.tsv"))
cat("Saved genotype and donor comparisons in", out, "\n")
