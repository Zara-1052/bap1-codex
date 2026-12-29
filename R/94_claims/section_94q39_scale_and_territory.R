# 94_claims/section_94q39_scale_and_territory.R
# Which genome is the denominator for the quoted percentages and scale factors?
# Unit    A reference base, a 50 bp bin, one adult library or its collection date
# Inputs  04a, 22a, 24e–f, 23co, laboratory percentile script and mask, manuscript
# Outputs 94_claims/tables/final/ with territory, factor, threshold and methods comparisons
# From research/R on EC2 run   Rscript 94_claims/section_94q39_scale_and_territory.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
trace <- "24_scale/tables/trace"
repaired <- "23_peak_coordinates/tables/24_scale/trace"
normalization <- "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization"
draft <- "/data2/codex/repos/astra-sources/research/bap1-paper.md"
bins <- read.delim("22_ubiquitin/tables/territory_by_chrom.tsv")
sequence <- read.delim("04_reference/tables/sequence.tsv")
quantiles <- read.delim(file.path(trace, "quantiles.tsv"))
factors <- read.delim(file.path(trace, "factors.tsv"))

# 94q39.1  Distinguish unreadable bins from N bases
# The class percentages exclude unreadable bins. The masked fraction
# includes them. Exact reference counts additionally distinguish N bases
# introduced by the lab from N bases already in the assembly.
classes <- bins %>% group_by(cls) %>% summarise(bins = sum(bins), .groups = "drop") %>%
   mutate(autosomal_percent = 100 * bins / sum(bins),
     readable_percent = if_else(cls == "unreadable", NA_real_,
                                100 * bins / sum(bins[cls != "unreadable"])))
reference <- sequence %>% filter(chrom %in% paste0("chr", 1:19))
masking <- reference %>%
   summarise(bases = sum(length), N_lab = sum(N_historical), N_initial = sum(N_full), N_added = sum(additional_N),
      N_percent = 100 * N_lab / bases, extra_percent = 100 * N_added / bases,
      rounded_bins = sum(ceiling(length / 50)), unreadable = classes$bins[classes$cls == "unreadable"],
      unreadable_percent = 100 * unreadable / rounded_bins)
stopifnot(sum(classes$bins) == masking$rounded_bins, masking$N_initial + masking$N_added == masking$N_lab)
print(classes)
print(masking)
write_precise(classes, file.path(out, "territory_classes.tsv"))
write_precise(masking, file.path(out, "territory_masking.tsv"))

# 94q39.2  The Methods describe local maxima and a 271-peak list
# Record the line numbers without executing the laboratory script.
# It discards bins zero in all tracks, then masks intervals and takes
# one percentile per column. An individual library can still have zeros.
methods <- readLines(draft, warn = FALSE)
lab <- readLines(file.path(normalization,"backup_backupnormalization.r"), warn = FALSE)
mask <- read.delim(file.path(normalization,"manual.mask.ultimate.bed"), header = FALSE,
                   col.names = c("chrom","start","end"))
find_line <- function(text, pattern) {
  index <- grep(pattern, text, fixed = TRUE)
  if (length(index) != 1L) stop("No unique line for ", pattern)
  index
}
steps <- data.frame(operation = c("drop all-zero bins", "read BED", "column percentile", "divide by first", "round"),
  line = vapply(c("zeros<-rowSums(covg)==0", "masked<-read.table", "quantile(x,.99)", "nf<-z/z[1]",
                  "round(mcols(sbw)$score / nf[s],2)"), function(x) find_line(lab,x), 1L), row.names = NULL)
line <- find_line(methods, "identified local maxima and generated a blacklist")
argument <- c("less than 10%", "Immunoblot", "single genome-wide factor",
              "Differential peak", "Ring1B (Figure S2C)")
arguments <- data.frame(line, keyword = argument,
    present = vapply(argument, function(x) grepl(tolower(x),tolower(methods[line]),fixed=TRUE), TRUE),
    row.names = NULL)
listed <- as.integer(sub(".*blacklist of ([0-9]+).*", "\\1", methods[line]))
bed <- data.frame(mentioned_peaks = listed, mask_rows = nrow(mask),
                  summed_width = sum(mask$end - mask$start), distinct_rows = nrow(distinct(mask)))
# Counts alone cannot determine whether a merger could explain the gap.
print(steps)
print(arguments)
print(bed)
write_precise(steps, file.path(out, "percentile_steps.tsv"))
write_precise(arguments, file.path(out, "methods_arguments.tsv"))
write_precise(bed, file.path(out, "mask_counts.tsv"))

# 94q39.3  Separate the final rescaling of the supplied inputs from
# a mutant/control comparison of total signal on the plotted tracks.
# Earlier inputs may already have been transformed. The final divisor
# and the cumulative plotted contrast are different measurements.
last <- quantiles %>% filter(type == "input") %>%
  select(lib, n_bins_kept, frac_kept_zero, z99, nf_z99) %>%
  left_join(factors %>% select(lib, genotype, date, rnorm_total_readable), by = "lib", relationship = "one-to-one") %>%
  mutate(final_multiplier = 1/nf_z99, change_percent = 100 * (final_multiplier - 1),
         within_ten = abs(change_percent) < 10)
date <- last %>% group_by(date) %>%
   summarise(mean_log_offset = mean(log2(rnorm_total_readable[genotype == "mut"])) -
              mean(log2(rnorm_total_readable[genotype == "ctrl"])),
             final_offset = mean(log2(final_multiplier[genotype == "mut"])) -
              mean(log2(final_multiplier[genotype == "ctrl"])), .groups = "drop")
average <- date %>% summarise(date = "mean", mean_log_offset = mean(mean_log_offset), final_offset = mean(final_offset))
offsets <- bind_rows(date, average) %>%
  mutate(percent_lower = 100 * (1 - 2^mean_log_offset), final_percent = 100 * (1 - 2^final_offset))
print(select(last, lib, frac_kept_zero, change_percent, within_ten))
print(offsets)
write_precise(last, file.path(out, "last_normalization.tsv"))
write_precise(offsets, file.path(out, "lab_total_shift.tsv"))

# 94q39.4  What occupies the upper tail?
# Count the selected bins per library before averaging proportions.
# Overlap with a gain is partly circular because the same adult
# experiments selected those loci. Contrast this with the separate
# exclusion of control-defined classes in 94q07.
high <- bind_rows(earlier = read.delim(file.path(trace, "threshold_location.tsv")),
                  workbook = read.delim(file.path(repaired, "threshold_location.tsv")), .id = "coordinates") %>%
  filter(type == "rnorm") %>% left_join(select(last, lib, genotype), by = "lib", relationship = "many-to-one") %>%
  mutate(ub_gain = n_ub_up / n_bins, domain = n_me3_only / n_bins)
tails <- high %>% group_by(coordinates, selection, genotype) %>%
  summarise(libraries = n(), gain_share = mean(ub_gain), domain_share = mean(domain),
            pooled_gain = sum(n_ub_up) / sum(n_bins), .groups = "drop")
print(tails)
write_precise(tails, file.path(out, "percentile_territory.tsv"))
cat("Saved the tissue and plotting denominators in", out, "\n")
