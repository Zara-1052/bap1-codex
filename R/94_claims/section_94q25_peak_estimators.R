# 94_claims/section_94q25_peak_estimators.R
# Can a single laboratory-scale estimator produce both quoted DiffBind effects?
# Unit    A unique-fragment share and plotted signal total in one adult H2AK119ub library
# Inputs  22e and 92o class shares, 24f totals and directly measured track effects
# Outputs 94_claims/tables/numbers/ with the per-library and per-date arguments for all routes
# From research/R run   Rscript 94_claims/section_94q25_peak_estimators.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ub <- "22_ubiquitin/tables"
revised <- "92_provenance/tables/overlay"
track_files <- c(as_read = "24_scale/tables/trace", workbook = "23_peak_coordinates/tables/24_scale/trace")
quoted <- c(up = .44, down = -.79)
read_shares <- function(file) {
  read.delim(file) %>% filter(mark == "H2AK119ubLate") %>%
    select(public_name, genotype, date, srr, readable_total, n_ov_up, n_ov_down)
}
shares <- bind_rows(as_read = read_shares(file.path(ub, "historical/library_shares.tsv")),
                    readable = read_shares(file.path(ub, "library_shares.tsv")),
                    workbook = read_shares(file.path(revised, "library_shares.tsv")), .id = "definition")
tracks <- read.delim(file.path(track_files[["as_read"]], "factors.tsv")) %>%
  transmute(public_name = paste0("H2AK119ubLate", lib), genotype, date, total = rnorm_total_readable)

# 94q25.1  Return each library's fragment share to its own plotted total
# This estimator is an explicit alternative from the final scale comparison
# in chapter 24. It uses the earlier report's mean-log offset convention.
# A direct sum over the corresponding BigWig intervals is a different quantity.
data <- shares %>%
  left_join(tracks, by = c("public_name", "date", "genotype"), relationship = "many-to-one") %>%
  mutate(up = n_ov_up / readable_total, down = n_ov_down / readable_total,
         up_scaled = up * total, down_scaled = down * total)
if (anyNA(data$total)) {
  print(filter(data, is.na(total)))
  stop("Missing plotted sample")
}
stopifnot(!anyDuplicated(data[c("definition", "public_name")]))
print(select(filter(data, date == "2024-07-25", definition == "as_read"),
             public_name, total, up, up_scaled, down, down_scaled))
write_precise(data, file.path(out, "peak_libraries.tsv"))

# 94q25.2  Preserve date pairing and the order of the logarithm
# The mean of log ratios equals the difference of mean log signals
# within each date. The log ratio of arithmetic means need not agree.
contrast <- function(value, genotype) {
  mean(log2(value[genotype == "mut"])) - mean(log2(value[genotype == "ctrl"]))
}
dates <- data %>% group_by(definition, date) %>%
   summarise(controls = sum(genotype == "ctrl"), mutants = sum(genotype == "mut"),
     mean_log = contrast(total, genotype),
     log_mean = log2(mean(total[genotype == "mut"]) / mean(total[genotype == "ctrl"])),
     up_depth = contrast(up, genotype), down_depth = contrast(down, genotype),
     up_scaled = contrast(up_scaled, genotype), down_scaled = contrast(down_scaled, genotype),
     .groups = "drop")
stopifnot(max(abs(dates$up_scaled - dates$up_depth - dates$mean_log)) < 1e-12,
          max(abs(dates$down_scaled - dates$down_depth - dates$mean_log)) < 1e-12)
print(filter(dates, definition == "as_read"))
write_precise(dates, file.path(out, "peak_dates.tsv"))

# 94q25.3  Test both signs and both displayed values
# The first review used the directly measured track. The next reviewer
# also tried the log ratio of date means. A third route uses the four
# within-date changes in mean log total, matching the printed offset table.
as_log <- dates %>% group_by(definition) %>%
  summarise(estimator = "mean log total", offset = mean(mean_log), up = mean(up_scaled),
            down = mean(down_scaled), .groups = "drop")
as_mean <- dates %>% group_by(definition) %>%
  summarise(estimator = "log mean total", offset = mean(log_mean), up = mean(up_depth + log_mean),
            down = mean(down_depth + log_mean), .groups = "drop")
direct <- bind_rows(lapply(track_files, function(folder) {
  read.delim(file.path(folder, "date_effects.tsv")) %>%
    filter(date != "mean_over_dates", scale == "lab_rnorm") %>%
    summarise(estimator = "plotted track sum", offset = mean(readable_total),
              up = mean(ub_up), down = mean(ub_down))
}), .id = "definition")
comparison <- bind_rows(as_log, as_mean, direct) %>% mutate(
  quoted_up = round(up, 2) == quoted["up"], quoted_down = round(down, 2) == quoted["down"],
  agrees = quoted_up & quoted_down)
print(comparison)
# Agreement identifies a compatible method. A pair of rounded values
# cannot tell us which intermediate calculation the author actually used.
write_precise(comparison, file.path(out, "coherent_peak_routes.tsv"))
cat("Saved alternative peak and track estimates in", out, "\n")
