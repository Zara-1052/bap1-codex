# 40_spatial/section_40a_nested_windows.R
# Do the same elements change differently at the center and in their flanks?
# Unit: a peak with a unique valid summit, a disjoint distance band and pool.
# Inputs: 03b full and centered panels for ATAC, two H3K27 marks, H2AK119ub
# and RING1B, plus the mm10 Cre and artifact masks.
# Outputs: 40_spatial/tables/{first_pass,paired_support}.tsv, panels/*.rds
# and historical/*_floating.rds for the initial subtraction method.
# Working directory: research/R
# Rscript 40_spatial/section_40a_nested_windows.R

suppressPackageStartupMessages(library(dplyr))
source("40_spatial/center_and_flanks.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
tables <- "40_spatial/tables"
panels <- "40_spatial/panels"
historical <- "40_spatial/historical"
for (d in c(tables, panels, historical)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
read_mask <- function(file) data.table::fread(file, header = FALSE, select = 1:3, data.table = FALSE,
                                             col.names = c("chrom","start","end"))
mask <- rbind(read_mask(file.path(mariner, "tads/cre_artifact_blacklist.bed")),
              read_mask(file.path(mariner, "abc/reference/mm10_merged_blacklist.bed")))
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))

# 1. Original exploratory screen. Different widths include different
# numbers of peaks with a common CpG. Do not interpret the difference
# between two of these rows as a within-peak change.
screen <- function(x, name, window) {
  bind_rows(lapply(sort(unique(x$direction)), function(label) {
    g <- x[x$direction == label, ]
    h <- g[g$clean & g$ncg > 0, ]
    rates <- fraction_pair(h)
    rates$sum <- rates$mc + rates$hmc
    bind_rows(lapply(marks, function(mark) {
      means <- colMeans(four_groups(100 * rates[[mark]]))
      effect <- changes(matrix(means, nrow = 1))
      data.frame(assay = name, window, group = label, mark, n = nrow(h),
        n_all = nrow(g), n_clean = sum(g$clean), as.list(means), as.data.frame(effect))
    }))
  }))
}
atac <- read_panel("atac", "core")
print(screen(atac, "atac", "core") %>% filter(mark == "hmc"))

# 2. The shoulder excludes the center. The outer flank excludes both.
# Multiply means by their own counts before subtraction. Recover integer
# thousandths from the original reporting grid to avoid assigning an
# artificial sign to a tie after floating-point subtraction.
subtract_windows <- function(outer, inner = NULL) {
  a <- fraction_pair(outer)
  if (!is.null(inner)) {
    stopifnot(identical(outer$row, inner$row), identical(outer$center, inner$center))
    b <- fraction_pair(inner)
  }
  n <- if (is.null(inner)) outer$ncg else outer$ncg - inner$ncg
  stopifnot(all(n >= 0))
  integer_means <- floating <- list()
  for (mark in c("mc","hmc")) {
    total <- a[[mark]] * outer$ncg
    total[outer$ncg == 0, ] <- 0
    if (!is.null(inner)) {
      excluded <- b[[mark]] * inner$ncg
      excluded[inner$ncg == 0, ] <- 0
      total <- total - excluded
    }
    rate <- total / ifelse(n == 0, NA, n)
    rate[rate < 0] <- 0
    rate[rate > 1] <- 1
    units <- rate * n * 1000
    stopifnot(max(abs(units - round(units)), na.rm = TRUE) < .1)
    floating[[mark]] <- 100 * rate
    integer_means[[mark]] <- 100 * (round(units) / ifelse(n == 0, NA, n * 1000))
  }
  floating$sum <- floating$mc + floating$hmc
  integer_means$sum <- integer_means$mc + integer_means$hmc
  list(n = n, exact = integer_means, floating = floating)
}
near <- read_panel("atac", "near")
local <- read_panel("atac", "local")
flank <- subtract_windows(local, near)
example <- which(atac$direction == "loss" & atac$ncg > 0 & flank$n > 0)[1]
print(atac[example, c("row","chrom","center","ncg","Fold","FDR")])
print(data.frame(library = sample_ids, center = 100 * fraction_pair(atac)$hmc[example, ],
                 flank = flank$exact$hmc[example, ], row.names = NULL))

# 3. Require the full peak and its ±2 kb span to clear both masks. An
# isolated summit has no tested neighbor within 4 kb, regardless of
# whether that neighbor changes. Retain the wider mask as a separate flag.
summit_metadata <- function(core, bands) {
  meta <- core %>% select(row, chrom, center, Fold, FDR, Conc_ctrl, Conc_mut, direction, clean,
          tss_dist, cgi, tss_dist_coding, ctcf_peak, ctcf_motif, peak_ctrl_atac, peak_ctrl_ac,
          protein_body, wt_active_enh, wt_active_prom, wt_biv, wt_poly)
  for (radius in c(2000L, 20000L)) {
    span <- data.frame(chrom = meta$chrom, start = meta$center - radius, end = meta$center + radius + 1L)
    meta[[paste0("clean_", radius/1000L, "k")]] <- !overlaps_bed(span, mask)
  }
  meta$isolated <- FALSE
  for (idx in split(seq_len(nrow(meta)), meta$chrom)) {
    i <- idx[order(meta$center[idx])]
    gap <- diff(meta$center[i])
    meta$isolated[i] <- c(Inf, gap) > 4000 & c(gap, Inf) > 4000
  }
  for (name in names(bands)) meta[[paste0("n_",name)]] <- bands[[name]]$n
  meta$selected <- with(meta, clean & clean_2k & n_core > 0 & n_flank > 0)
  meta
}

# 4. Retain row indices for all valid summits, including failed support.
# A CpG in two overlapping intervals is counted once for each peak.
build_bands <- function(assay) {
  core <- read_panel(assay, "core")
  near <- read_panel(assay, "near")
  local <- read_panel(assay, "local")
  stopifnot(all(core$start == core$center - 200 & core$end == core$center + 201))
  first <- bind_rows(screen(core, assay, "core"), screen(near, assay, "near"),
                     screen(read_panel(assay, "body"), assay, "body"), screen(local, assay, "local"))
  bands <- list(core = subtract_windows(core), inner = subtract_windows(near, core),
                flank = subtract_windows(local, near))
  metadata <- summit_metadata(core, bands)
  saveRDS(metadata, file.path(panels, paste0(assay, "_metadata.rds")))
  saveRDS(lapply(bands, "[[", "exact"), file.path(panels, paste0(assay, "_percent.rds")))
  saveRDS(lapply(bands, "[[", "floating"), file.path(historical, paste0(assay, "_floating.rds")))
  summary <- metadata %>% group_by(group = direction) %>%
    summarise(assay = assay, valid_summit = n(), clean_2k = sum(clean & clean_2k),
      core_observed = sum(clean & n_core > 0), clean = sum(clean), ncore = sum(n_core[selected]),
      nflank = sum(n_flank[selected]), selected = sum(selected), .groups = "drop")
  print(summary)
  list(first = first, support = summary)
}
results <- parallel::mclapply(assays, build_bands, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(results, is.list, TRUE))) stop("Inspect the failed assay in results")
write_precise(bind_rows(lapply(results, "[[", "first")), file.path(tables, "first_pass.tsv"))
write_precise(bind_rows(lapply(results, "[[", "support")), file.path(tables, "paired_support.tsv"))
cat("Saved measurements in", panels, "and screening tables in", tables, "\n")
