# 95_lab_review/section_95lr02_peak_populations.R
# Why does the answer depend on which population counts as a comparison?
# Unit: one developmental H2AK119ub interval, one tested adult peak or
# one peak-by-DNA-modification call. These are separate populations.
# Inputs: 65y3–4 fixed intervals, 31g/h memberships and 09a call tables.
# Outputs: loss_rates.tsv, compartment_rates.tsv, peak_calls.tsv,
# changed_decisions.tsv and supported_peaks.tsv.gz.
# Working directory: research/R
# Rscript 95_lab_review/section_95lr02_peak_populations.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "95_lab_review/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dev <- "65_histones/06_development/tables"
contact <- "31_panels/tables"
dna <- "09_endpoint_effects/tables"
threshold <- .05
data.table::setDTthreads(2)
read_rows <- function(folder, name) data.table::fread(file.path(folder, name),
                                                    data.table = FALSE, na.strings = "NA")

# 1. If loss during normal development reduces the chance of detecting an
# adult peak, requiring an adult call could hide a recurring loss. Start at
# developmental intervals and use adult fragment counts at every one.
annotations <- read_rows(dev, "counts.tsv.gz") %>% select(dev_id, region, group)
adult <- read_rows(dev, "tests.tsv.gz") %>% filter(method == "none")
all_regions <- annotations %>% left_join(adult, by = c("dev_id", "region"), relationship = "one-to-one")
missing <- filter(all_regions, is.na(eligible))
if (nrow(missing)) { print(head(missing)); stop("Missing adult eligibility") }
print(count(all_regions, region, eligible))
measured <- all_regions %>% filter(eligible) %>%
    mutate(normal_loss = group == "dn", mutant_loss = coefficient < 0 & q < threshold)
print(with(subset(measured, region == "full"), table(normal_loss, mutant_loss)))
loss_rates <- measured %>% group_by(region, normal_loss) %>%
    summarise(n = n(), losses = sum(mutant_loss), pct = 100 * losses / n, .groups = "drop")
print(loss_rates)
write_precise(loss_rates, file.path(out, "loss_rates.tsv"))

# 2. The compartment comparison selects on adult peak status. All other
# tested H2AK119ub peaks form its reference. The earlier audit capped widths
# at 10 kb. The later comparison uses the original widths and reapplies masks.
capped <- read_rows(contact, "adult_members.tsv.gz") %>% filter(assay == "K119ub") %>%
    transmute(version = "cap", chrom, start, end, gain = up, in_A = hit_A_cmpt)
full <- read_rows(contact, "full_members.tsv.gz") %>% filter(assay == "K119ub", stage == "adult") %>%
    transmute(version = "full", chrom, start, end, gain = up, in_A = paper_A_cmpt)
members <- bind_rows(capped, full)
if (anyNA(members)) { print(head(members[!complete.cases(members), ])); stop("Unknown overlap") }
print(count(members, version, gain, in_A))
overlap <- members %>% group_by(version) %>% summarise(
    hits = sum(gain & in_A), n = sum(gain),
    comparison_hits = sum(!gain & in_A), comparison_n = sum(!gain), .groups = "drop") %>%
    mutate(log2OR = log2((hits + .5) * (comparison_n - comparison_hits + .5) /
                         ((n - hits + .5) * (comparison_hits + .5))))
print(overlap)
write_precise(overlap, file.path(out, "compartment_rates.tsv"))
write_precise(members, file.path(out, "compartment_members.tsv.gz"))
# The old figure encoded a different reference. Its odds ratio is a
# documented property of the historical panel, not a result of these counts.
drawing <- read_rows(contact, "svg_cells.tsv") %>%
    filter(panel == "1C", query == "K119ub_up", target == "A_cmpt") %>%
    select(query, target, n_query, observed, log2OR)
stopifnot(nrow(drawing) == 1L)
print(drawing)
write_precise(drawing, file.path(out, "displayed_compartment.tsv"))

# 3. The DNA model requires measurements across pools. The group below
# threshold now excludes supported decreases as well as supported gains.
# Keep unadjusted signs separate from changes that pass each BH family.
peaks <- read_rows(dna, "adult_peaks_effects.tsv.gz") %>% filter(mark == "mc") %>%
    mutate(up = q < threshold & beta > 0, down = q < threshold & beta < 0)
stopifnot(!anyDuplicated(peaks$row_id), all(peaks$call == as.integer(peaks$up) - as.integer(peaks$down)))
peak_calls <- peaks %>% group_by(Annotation) %>%
    summarise(n = n(), higher = sum(up), lower = sum(down), .groups = "drop")
print(peak_calls)
write_precise(peaks, file.path(out, "supported_peaks.tsv.gz"))
write_precise(peak_calls, file.path(out, "peak_calls.tsv"))

# 4. Recount the switches at the old tested loci. A newly measured
# region has no previous decision and cannot have switched classification.
collections <- c("adult_peaks", "P12_peaks", "adult_genes", "P12_genes")
changed <- lapply(collections, function(stem) {
    data <- read_rows(dna, paste0(stem, "_effects.tsv.gz"))
    data %>% filter(archived, original_call != call) %>%
        transmute(collection = stem, row_id, chrom, zero_based_start, exclusive_end,
                  mark, edge_added, original_call, endpoint_call, call, original_q, endpoint_q, q)
}) %>% bind_rows()
print(count(changed, collection, edge_added))
cat(nrow(changed), "changed decisions in", nrow(distinct(changed, collection, row_id)), "regions\n")
write_precise(changed, file.path(out, "changed_decisions.tsv"))
cat("Saved all reference populations and decision changes under", out, "\n")
