# 94_claims/section_94q06_shared_collection.R
# Does sharing one collection date explain the H2AK119ub trend across control H3K27ac levels?
# Unit    An adult H3K27ac element, its level-defining date and the dates of genotype comparison
# Inputs  22g and earlier peak counts, readable totals, 20a public sample labels
# Outputs 94_claims/tables/activity/ with assignments, date-specific changes, curves and endpoints
# From research/R run   Rscript 94_claims/section_94q06_shared_collection.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/activity"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
temporal <- "22_ubiquitin/tables/temporal"
public <- read.delim("20_fragments/tables/public_metadata.tsv")
minimum_count <- 60L
offset <- 0.5
variants <- c("published", "excl_level_date", "disjoint_dates")

# 94q06.1  Identify the date shared by the two assays
# The date, sex, age and date of birth match. These fields alone cannot
# confirm that the same mouse supplied both libraries.
libraries <- read.delim(file.path(temporal, "libraries.tsv")) %>% filter(age == "adult")
linked <- libraries %>% left_join(select(public, public_name, run_accession, collection_date,
                 sex, birth_date, age_in_days = age), by = c("name" = "public_name"),
                 relationship = "one-to-one")
unmatched <- filter(linked, is.na(run_accession) | date != collection_date)
if (nrow(unmatched)) {
  print(unmatched)
  stop("Reconcile library dates before excluding a collection")
}
ac_dates <- sort(unique(libraries$date[libraries$mark == "ac"]))
ub_dates <- sort(unique(libraries$date[libraries$mark == "ub"]))
overlap <- intersect(ac_dates, ub_dates)
stopifnot(length(overlap) == 1L)
print(filter(linked, date == overlap) %>% select(name, genotype, date, sex, birth_date, age_in_days))
write_precise(linked, file.path(out, "samples.tsv"))

# 94q06.2  Require enough fragments across all adult libraries of each mark
# A half-count is added to every peak count before library scaling. The
# historical curve counted all fragments inside a nominated element and
# used the readable library total. A second pass uses readable counts too.
read_elements <- function(folder) {
  all <- data.table::fread(file.path(folder, "peak_counts.tsv.gz"), nThread = 1, data.table = FALSE)
  meta <- read.delim(file.path(folder, "libraries.tsv")) %>% filter(age == "adult")
  stopifnot(!anyDuplicated(all$id), !anyDuplicated(meta$name), identical(meta, libraries))
  counts <- as.matrix(all[meta$name])
  screen <- data.frame(id = all$id, n_ac = rowSums(counts[, meta$mark == "ac"]),
                       n_ub = rowSums(counts[, meta$mark == "ub"])) %>%
    mutate(base_ok = n_ac >= minimum_count & n_ub >= minimum_count)
  cpm <- sweep(counts[screen$base_ok, , drop = FALSE] + offset, 2, meta$readable_total, "/") * 1e6
  rownames(cpm) <- screen$id[screen$base_ok]
  list(screen = screen, cpm = cpm)
}
elements <- read_elements(temporal)
print(count(elements$screen, base_ok))
write_precise(elements$screen, file.path(out, "element_support.tsv.gz"))

# 94q06.3  Separate the control level from its associated change
# Compute each log ratio from the arithmetic mean of scaled counts
# within genotype and date. Each date contributes one change per peak.
by_date <- function(cpm, target) {
  meta <- filter(libraries, mark == target)
  dates <- sort(unique(meta$date))
  changes <- lapply(dates, function(d) {
    controls <- meta$name[meta$date == d & meta$genotype == "ctrl"]
    mutants <- meta$name[meta$date == d & meta$genotype == "mut"]
    if (!length(controls) || !length(mutants)) stop(target, " has incomplete contrast on ", d)
    log2(rowMeans(cpm[, mutants, drop = FALSE])) - log2(rowMeans(cpm[, controls, drop = FALSE]))
  })
  result <- do.call(cbind, changes)
  colnames(result) <- dates
  result
}
control_level <- function(cpm, day) {
  control <- filter(libraries, date == day, mark == "ac", genotype == "ctrl")
  value <- log2(rowMeans(cpm[, control$name, drop = FALSE]))
  # Right-closed deciles retain all elements tied at an internal
  # cutoff on the lower side. A repeated quantile would be ambiguous.
  edges <- as.numeric(quantile(value, (0:10) / 10, type = 7))
  if (anyDuplicated(edges)) stop("Repeated quantile on ", day)
  decile <- cut(value, breaks = edges, labels = FALSE, include.lowest = TRUE, right = TRUE)
  data.frame(id = rownames(cpm), level_date = day, value, decile,
             lower = edges[decile], upper = edges[decile + 1L], at_upper = value == edges[decile + 1L])
}
first <- control_level(elements$cpm, overlap)
print(first %>% group_by(decile) %>% summarise(n = n(), at_upper = sum(at_upper), high = max(value)))
ub <- by_date(elements$cpm, "ub")
ac <- by_date(elements$cpm, "ac")
example <- first %>% mutate(ac_held = rowMeans(ac[, colnames(ac) != overlap]),
   ub_all = rowMeans(ub), ub_held = rowMeans(ub[, colnames(ub) != overlap]))
print(head(example))
write_precise(example, file.path(out, "shared_split.tsv.gz"))

# 94q06.4  Contrast three date policies
# Omitting the shared date only in its own split separates selection
# from measurement while retaining the high-gain date in other splits.
# Omitting it everywhere also changes which dates the mean represents.
activity_curves <- function(cpm) {
  ac <- by_date(cpm, "ac")
  ub <- by_date(cpm, "ub")
  assignments <- by_ub <- policies <- list()
  for (day in ac_dates) {
    x <- control_level(cpm, day)
    assignments[[day]] <- x
    held_ac <- rowMeans(ac[, ac_dates != day, drop = FALSE])
    choices <- list(published = ub_dates, excl_level_date = setdiff(ub_dates, day),
                    disjoint_dates = setdiff(ub_dates, ac_dates))
    for (variant in variants) {
      dates <- choices[[variant]]
      curve <- x %>% mutate(ub = rowMeans(ub[, dates, drop = FALSE]), ac = held_ac) %>%
        group_by(level_date, decile) %>% summarise(elements = n(), ub = mean(ub), ac = mean(ac),
            dates = paste(dates, collapse = ","), variant = variant, .groups = "drop")
      policies[[paste(day, variant)]] <- curve
    }
    for (measurement in ub_dates) {
      by_ub[[paste(day, measurement)]] <- x %>% mutate(value = ub[, measurement]) %>%
        group_by(level_date, decile) %>% summarise(ub_date = measurement, change = mean(value),
                                                  .groups = "drop")
    }
  }
  list(assigned = bind_rows(assignments), curves = bind_rows(policies), single = bind_rows(by_ub))
}
sets <- list(original = elements, readable = read_elements(file.path(temporal, "readable_only")),
             half = read_elements("22_ubiquitin/tables/historical/temporal"))
stopifnot(identical(sets$original$cpm, sets$half$cpm))
results <- lapply(sets, function(s) activity_curves(s$cpm))
assignments <- bind_rows(lapply(results, "[[", "assigned"), .id = "version")
curves <- bind_rows(lapply(results, "[[", "curves"), .id = "version")
single <- bind_rows(lapply(results, "[[", "single"), .id = "version")
averages <- curves %>% group_by(version, variant, decile) %>%
  summarise(ub = mean(ub), ac = mean(ac), .groups = "drop")
slopes <- averages %>% group_by(version, variant) %>%
  summarise(low = ub[decile == 1], high = ub[decile == 10], slope = high - low,
            ac_low = ac[decile == 1], ac_high = ac[decile == 10], ac_minimum = min(ac),
            ac_lowest_decile = decile[which.min(ac)], .groups = "drop")
print(slopes)
write_precise(assignments, file.path(out, "assigned_deciles.tsv.gz"))
write_precise(curves, file.path(out, "date_policies.tsv"))
write_precise(averages, file.path(out, "curves.tsv"))
write_precise(slopes, file.path(out, "endpoints.tsv"))

# 94q06.5  Is this date unusual even when another date defines the level?
# This reproduces a hand calculation in the follow-up. The shared date
# supplied one quarter of the ub measurements in one of three level
# assignments. Treating the other assignments as its comparison assumes
# that the same date-specific effect transfers between different deciles.
endpoints <- single %>% group_by(version, level_date, ub_date) %>%
  summarise(dec1 = change[decile == 1], dec10 = change[decile == 10],
            slope_10_minus_1 = dec10 - dec1, .groups = "drop")
extra <- endpoints %>% group_by(version, level_date) %>%
  summarise(shared = level_date[1] == overlap,
     relative_slope = slope_10_minus_1[ub_date == overlap] - mean(slope_10_minus_1[ub_date != overlap]),
     .groups = "drop")
indicator <- extra %>% group_by(version) %>%
  summarise(additional = relative_slope[shared] - mean(relative_slope[!shared]),
            component = additional / length(ub_dates) / length(ac_dates), .groups = "drop")
print(indicator)
write_precise(single, file.path(out, "each_ub_date.tsv"))
write_precise(endpoints, file.path(out, "slope_by_date.tsv"))
write_precise(extra, file.path(out, "excess_slope.tsv"))
write_precise(indicator, file.path(out, "overlap_contribution.tsv"))
cat("Saved date-specific and fully held-out comparisons in", out, "\n")
