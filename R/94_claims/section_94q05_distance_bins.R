# 94_claims/section_94q05_distance_bins.R
# How much of the plotted H2AK119ub gradient comes from unmarked chromatin?
# Unit    A 50 bp bin or a unique fragment midpoint within a distance class
# Inputs  20a public metadata, 22 sensitivity counts and territory, 92o3–5 workbook-start results
# Outputs 94_claims/tables/distance/ with code assignments, pooled composition and date effects
# From research/R run   Rscript 94_claims/section_94q05_distance_bins.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/distance"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source_dirs <- c(as_read = "22_ubiquitin/tables", workbook = "92_provenance/tables/overlay")
meta <- read.delim("20_fragments/tables/public_metadata.tsv")
libraries <- read.delim("22_ubiquitin/tables/library_key.tsv") %>%
  filter(mark == "ub", stage == "adult")
distance <- c("in_peak", "0-0.5kb", "0.5-1kb", "1-2kb", "2-5kb", "5-10kb", "10-20kb", "20-50kb",
              "50-100kb", "100-200kb", "200-500kb", ">500kb")
controls <- filter(meta, grepl("^H2AK119ubLateCtrl[0-9]$", public_name))
stopifnot(nrow(controls) == 6L, !anyDuplicated(libraries$srr),
          setequal(controls$run_accession, libraries$srr[libraries$genotype == "ctrl"]))

# 94q05.1  Recover the separate labels in each crossed bin code
# Distance is to a control H3K27ac peak. Another assay can still mark an
# apparently distant bin. Inspect the first active or flank bin beyond 5 kb.
decode_classes <- function(d) {
  d %>% mutate(lab = code %% 8, overlay = (code %/% 8) %% 4,
    band = (code %/% 32) %% 12, nuclear_tier = (code %/% (32 * 12)) %% 6,
    total_tier = code %/% (32 * 12 * 6), distance = distance[band + 1L],
    gene_set = if_else(nuclear_tier == 0, "intergenic", "genic"),
    panelB_set = !lab %in% c(5, 6, 7) & !overlay %in% c(1, 2),
    quiet_only = lab %in% 0:1 & overlay == 0,
    category = case_when(quiet_only ~ "quiet_no_diffbind",
       lab %in% 0:1 & overlay == 3 ~ "quiet_in_invariant_peak", lab == 2 ~ "flank",
       lab == 3 ~ "ub_other", lab == 4 ~ "active", TRUE ~ "excluded"))
}
lookup <- function(root) {
  territory <- read.delim(file.path(root, "variant_territory.tsv")) %>%
    filter(scheme == "main") %>% select(code, count = bins) %>% decode_classes()
  counts <- data.table::fread(file.path(root, "sensitivity/variant_counts.tsv.gz"),
                              nThread = 1, data.table = FALSE) %>%
    filter(mapping == "lab", variant == "q30_dedup", scheme == "main") %>%
    select(srr, code, count) %>%
    left_join(select(libraries, srr, library, genotype, date), by = "srr", relationship = "many-to-one") %>%
    decode_classes()
  stopifnot(!anyDuplicated(territory$code), !anyDuplicated(counts[c("srr", "code")]),
            !anyNA(counts$library), setequal(counts$srr, libraries$srr),
            all(counts$code %in% territory$code))
  list(counts = counts, territory = territory)
}
versions <- lapply(source_dirs, lookup)
bins <- bind_rows(lapply(versions, "[[", "territory"), .id = "start_rule")
fragments <- bind_rows(lapply(versions, "[[", "counts"), .id = "start_rule")
print(head(filter(bins, panelB_set, band >= 5, category %in% c("active", "flank"))))
write_precise(bins, file.path(out, "bin_codes.tsv.gz"))
write_precise(fragments, file.path(out, "fragment_codes.tsv.gz"))

# 94q05.2  Measure the composition of the plotted set
# Pool counts over six controls before dividing. The alternative
# denominator is unweighted genomic territory measured in 50 bp bins.
selected <- bind_rows(territory_bins = bins,
                     control_fragments_6libs = filter(fragments, genotype == "ctrl"), .id = "measure") %>%
  filter(panelB_set)
pooled <- selected %>% group_by(start_rule, measure, gene_set, band, distance, category) %>%
  summarise(n = sum(as.numeric(count)), .groups = "drop_last") %>%
  mutate(total = sum(n), fraction = n / total) %>% ungroup()
composition <- pooled %>% select(-n, -total) %>%
  tidyr::pivot_wider(names_from = category, values_from = fraction, values_fill = 0) %>%
  mutate(frac_not_quiet = 1 - quiet_no_diffbind)
far <- composition %>% filter(measure == "control_fragments_6libs", band %in% 5:8)
print(far %>% group_by(start_rule) %>% summarise(low = min(frac_not_quiet), high = max(frac_not_quiet)))
print(filter(composition, measure == "control_fragments_6libs", band == 11))
write_precise(pooled, file.path(out, "pooled_counts.tsv"))
write_precise(composition, file.path(out, "composition.tsv"))

# 94q05.3  Compare the actual plot and the narrower set quoted in the text
# Every denominator includes all readable fragments. A missing class in
# one run has a count of zero. When the class is absent throughout a date,
# both log shares are minus infinity and their difference is undefined.
depth <- fragments %>% filter(lab != 7) %>%
  group_by(start_rule, library, date, genotype) %>% summarise(total = sum(count), .groups = "drop")
numerators <- fragments %>% filter(gene_set == "intergenic") %>%
  tidyr::pivot_longer(c(panelB_set, quiet_only), names_to = "set", values_to = "selected") %>%
  filter(selected) %>% group_by(start_rule, library, band, set) %>%
  summarise(reads = sum(count), .groups = "drop")
panel <- tidyr::crossing(depth, band = 0:11, set = c("panelB_set", "quiet_only")) %>%
  left_join(numerators, by = c("start_rule", "library", "band", "set"), relationship = "one-to-one") %>%
  mutate(distance = distance[band + 1L], reads = coalesce(reads, 0L),
         share = reads / total, log_share = log2(share))
by_date <- panel %>% group_by(start_rule, set, band, distance, date) %>%
  summarise(mutant = mean(log_share[genotype == "mut"]), control = mean(log_share[genotype == "ctrl"]),
            log2_change = mutant - control, .groups = "drop")
curves <- by_date %>% group_by(start_rule, set, band, distance) %>%
  summarise(mean = mean(log2_change), min = min(log2_change), max = max(log2_change),
            dates = sum(is.finite(log2_change)), .groups = "drop")
print(filter(curves, band %in% c(5, 11)))
write_precise(panel, file.path(out, "library_shares.tsv"))
write_precise(by_date, file.path(out, "date_changes.tsv"))
write_precise(curves, file.path(out, "distance_effects.tsv"))

# 94q05.4  Keep the coordinate correction distinct from the label change
difference <- curves %>% select(start_rule, set, distance, mean) %>%
  tidyr::pivot_wider(names_from = start_rule, values_from = mean) %>%
  mutate(change = workbook - as_read, sign_changed = sign(workbook) != sign(as_read),
         printed_change = round(workbook, 2) != round(as_read, 2))
print(filter(difference, printed_change | sign_changed))
write_precise(difference, file.path(out, "coordinate_effect.tsv"))
cat("Saved the three denominators and both curves in", out, "\n")
