# 09_endpoint_effects/section_09b_matched_geometry.R
# Does the stronger association in adults survive identical peak geometry?
# Unit: a library measured at a full peak and its own 401 bp summit.
# Inputs: 01a–c library, CpG and count matrices, two sets of H2AK119ub
# DiffBind results, artifact masks. Keep the age that selected a peak distinct
# from the age of the DNA measurement made at that peak.
# Outputs: 09_endpoint_effects/tables/{age_comparison.rds,same_peak.tsv,
# same_peak_support.tsv,geometry_exclusions.tsv.gz} and figures/same_peak.pdf
# Working directory: research/R
# Rscript 09_endpoint_effects/section_09b_matched_geometry.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("shared/measurements.R")
source("shared/precision.R")
source("shared/pools.R")
tables <- "09_endpoint_effects/tables"
figures <- "09_endpoint_effects/figures"
for (d in c(tables, figures)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
mariner <- file.path(Sys.getenv("BAP1_REPOS", "/data2/codex/repos"), "mariner_hi-c")
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
files <- c(adult = file.path(mariner, "peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt"),
           P12 = file.path(lab, "workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt"))
chromosomes <- paste0("chr", 1:19)
meta <- readRDS("01_measurements/tables/library_qc.rds")
stopifnot(all(meta$stage == rep(c("P12","adult"), each = 8)),
          all(meta$condition == rep(rep(c("control","mutant"), each = 4), 2)),
          all(meta$sex == rep(c("female","female","male","male"), 4)),
          all(meta$batch[9:16] == rep(1:2, 4)))
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
read_mask <- function(path) data.table::fread(path, header = FALSE, select = 1:3, data.table = FALSE,
                                              col.names = c("chrom","start","end"))
mask <- rbind(read_mask(file.path(mariner, "tads/cre_artifact_blacklist.bed")),
              read_mask(file.path(mariner, "abc/reference/mm10_merged_blacklist.bed")))
marks <- c(mc = "num_mC", hmc = "num_hmC", modc = "num_modC")

# 1. A valid summit must be unique, lie in the full peak and span 401 bp.
# Either geometry touching a mask excludes the pair. These are separate
# selections at the two ages, not a one-to-one map between peak lists.
select_peaks <- function(age) {
  p <- data.table::fread(files[age], na.strings = c("", "NA"), data.table = FALSE) %>%
    mutate(source_idx = row_number() - 1L) %>% filter(Peak_Chr %in% chromosomes) %>%
    mutate(group = case_when(FDR < .05 & Fold > 0 ~ "gain", FDR < .05 & Fold < 0 ~ "loss", TRUE ~ "other"),
           chrom = Peak_Chr, start = Peak_Start - 1L, end = Peak_End,
           a = Summit_Start - 1L, b = Summit_End, center = (a + b) %/% 2L, selection = age)
  site <- p[c("Summit_Chr","a","b")]
  p$unique <- !(duplicated(site) | duplicated(site, fromLast = TRUE))
  valid <- with(p, !is.na(a) & !is.na(b) & !is.na(Summit_Chr) & Summit_Chr == chrom &
                    center >= start & center < end & b - a == 401L)
  p$center_inside <- valid
  p$mask_full <- overlaps_bed(p, mask)
  p$mask_summit <- NA
  p$mask_summit[valid] <- overlaps_bed(transmute(p[valid, ], chrom, start = a, end = b), mask)
  p$accepted <- p$unique & valid & !p$mask_full & !p$mask_summit
  stopifnot(all(p$width == p$end - p$start))
  print(table(p$accepted, p$group))
  p
}
choices <- bind_rows(select_peaks("adult"), select_peaks("P12"))
excluded <- filter(choices, !accepted)
data.table::fwrite(excluded, file.path(tables, "geometry_exclusions.tsv.gz"), sep = "\t", na = "NA")
accepted <- choices %>% filter(accepted) %>%
  select(source_idx, chrom, start, end, a, b, center, group, width, FDR, Fold, selection)

# 2. Keep dyads covered in all 16 pools with mean depth at least 10 at
# each age separately. Here every site gets one vote within the interval.
# The DNA support rule does not depend on the age of peak selection.
measure_both <- function(chr) {
  x <- filter(accepted, chrom == chr)
  pos <- read_sites(chr)$pos
  first <- read_counts("P12", chr)
  last <- read_counts("adult", chr)
  early <- first[, , "num_modC"] + first[, , "num_C"]
  late <- last[, , "num_modC"] + last[, , "num_C"]
  depth <- cbind(early, late)
  stopifnot(identical(colnames(depth), meta$sample_id))
  use <- matrixStats::rowMins(depth) > 0 & rowMeans(early) >= 10 & rowMeans(late) >= 10
  pos <- pos[use]
  regions <- list(full = site_bounds(pos, x$start, x$end), summit = site_bounds(pos, x$a, x$b))
  values <- list()
  for (band in names(regions)) values[[paste0(band, "_n")]] <- regions[[band]]$n
  example <- floor(seq(0, nrow(x) - 1, length.out = 5)) + 1L
  for (mark in names(marks)) for (j in 1:16) {
    count <- if (j <= 8) first[use, j, marks[[mark]]] else last[use, j - 8L, marks[[mark]]]
    level <- 100 * count / depth[use, j]
    total <- c(0, cumsum(level))
    for (band in names(regions)) {
      limits <- regions[[band]]
      # The archived array uses a placeholder zero for an empty span.
      # 'covered' below excludes both spans from every contrast in that case.
      mean_pct <- (total[limits$right + 1L] - total[limits$left + 1L]) / pmax(1L, limits$n)
      values[[paste(band, mark, j - 1L, sep = "_")]] <- mean_pct
      for (i in example[limits$n[example] > 0L]) {
        indices <- seq.int(limits$left[i] + 1L, limits$right[i])
        stopifnot(abs(mean(level[indices]) - mean_pct[i]) < 2e-7)
      }
    }
  }
  result <- cbind(x, as.data.frame(values))
  result$covered <- result$full_n > 0 & result$summit_n > 0
  cat(chr, length(pos), "common high-depth sites,", sum(result$covered), "covered peaks\n")
  result
}
by_chr <- parallel::mclapply(chromosomes, measure_both, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(by_chr, is.data.frame, TRUE))) stop("Failure in a chromosome. Inspect by_chr.")
measured <- bind_rows(by_chr)
saveRDS(measured, file.path(tables, "age_comparison.rds"))
support <- measured %>% group_by(selection, group) %>%
  summarise(eligible = n(), n = sum(covered), width_median = median(width),
            n_central = sum(summit_n > 0), n_full = sum(full_n > 0), .groups = "drop")
print(support)
write_precise(support, file.path(tables, "same_peak_support.tsv"))

# 3. Each peak has equal weight in its library. Compare gain and other
# within each library before contrasting genotypes. Use all peaks in the
# first row and successively omit one whole autosome in the next 19.
matched_means <- function(x, band, mark) {
  cols <- paste(band, mark, 0:15, sep = "_")
  values <- as.matrix(x[cols])
  stopifnot(setequal(x$chrom, chromosomes))
  means <- t(vapply(c("all", chromosomes), function(omit) {
    colMeans(values[x$chrom != omit, , drop = FALSE])
  }, numeric(16)))
  pool_contrasts(means)
}
adult_gains <- filter(measured, covered, selection == "adult", group == "gain")
adult_other <- filter(measured, covered, selection == "adult", group == "other")
delta <- matched_means(adult_gains, "full", "modc") - matched_means(adult_other, "full", "modc")
print(age_intervals(delta))

# 4. Repeat for each selection, chemical outcome and geometry. For the
# width sensitivity subtract summit from full in the same pool.
estimates <- list()
for (age in c("P12", "adult")) for (mark in names(marks)) {
  x <- filter(measured, covered, selection == age)
  stopifnot(!anyDuplicated(x[c("chrom","start","end")]))
  groups <- split(x, x$group)
  full <- lapply(groups, matched_means, band = "full", mark = mark)
  summit <- lapply(groups, matched_means, band = "summit", mark = mark)
  bands <- list(full = full, summit = summit, full_minus_summit = Map(`-`, full, summit))
  for (band in names(bands)) {
    values <- bands[[band]]
    values$gain_vs_other <- values$gain - values$other
    values$loss_vs_other <- values$loss - values$other
    for (name in names(values)) {
      estimates[[paste(age, mark, band, name)]] <- data.frame(selection = age, mark, geometry = band,
        group = name, age_intervals(values[[name]]))
    }
  }
}
effects <- bind_rows(estimates)
write_precise(effects, file.path(tables, "same_peak.tsv"))
plot_data <- effects %>% filter(mark == "modc", group == "gain_vs_other", geometry != "full_minus_summit") %>%
  mutate(term = factor(term, levels = c("P12", "adult", "interaction"),
                       labels = c("P12", "Adult", "Adult minus P12")),
         selection = if_else(selection == "P12", "Selected at P12", "Selected in adults"))
print(select(plot_data, selection, geometry, term, value, pool_low, pool_high))
p <- ggplot(plot_data, aes(value, term, colour = geometry)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(aes(xmin = pool_low, xmax = pool_high), position = position_dodge(width = .45)) +
  scale_colour_manual(values = c(full = "#116959", summit = "#604897"), labels = c("Full peak", "401 bp summit")) +
  facet_wrap(~ selection) + labs(title = "The total modification contrast grows with age",
    subtitle = "Mutant minus control at H2AK119ub gains, less the same difference at peaks below cutoff.",
    x = "Total modified CG contrast (percentage points, 95% pool interval)", y = NULL, colour = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(figures, "same_peak.pdf"), p, width = 9.2, height = 4.4, device = cairo_pdf)
cat("Saved matched geometries and estimates in", tables, "and figure in", figures, "\n")
