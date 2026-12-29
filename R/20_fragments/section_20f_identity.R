# 20_fragments/section_20f_identity.R
# Can fragments identify a numbered plotting track after removing shared signal?
# Unit: library by candidate track across Frank reference or lineage atlas sites.
# Inputs: 20d counts, 50 bp track means over the same windows, registration.
# Outputs: tables/*_track_match.tsv, *_mapping.tsv, residual_mapping.tsv and
# identity_consequences.tsv.
# Working directory: research/R
# Rscript 20_fragments/section_20f_identity.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("20_fragments/site_inputs.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
count_dir <- Sys.getenv("BAP1_SITE_DIRECTORY",file.path(out,"site_counts"))
track_index <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
registration <- fread("../investigations/nuclear/results/temporal_split_samples.tsv",
                      colClasses = list(character = "nominal_date"))
sites <- readRDS(file.path(count_dir, "panels.rds"))$sites
libraries <- fread(file.path(count_dir, "libraries.tsv"))
panels <- c("frank","lineage")
assays <- c("H3K27acEarly","H3K27acLate","ATAC")
if (nzchar(Sys.getenv("BAP1_COUNT_ASSAY"))) assays <- Sys.getenv("BAP1_COUNT_ASSAY")

# 20f.1  Remove library depth before comparing shapes ----
# Mean normalization precedes the logarithm. Shared peaks cause high
# correlations across many tracks, including other animals.
log_profile <- function(x) log1p(sweep(x, 2L, colMeans(x), "/"))
center_sites <- function(x) x - rowMeans(x)
profile_columns <- list(proper = "proper_500", unique = "unique_500")
get_counts <- function(samples) {
  lapply(samples, function(name) {
    x <- readRDS(file.path(count_dir, paste0(name, ".rds")))
    x[, unlist(profile_columns), drop = FALSE]
  })
}
get_tracks <- function(panel, track_names) {
  table <- near_table(panel,track_names)
  if (!all(table$index_anchor == sites$i[sites$source == panel])) stop("Check anchor order ", panel)
  log_profile(as.matrix(table[, track_names, drop = FALSE]))
}

# 20f.2  Retain the one-sided historical residual for comparison ----
# It subtracts the site mean from the tracks across both genotypes but
# leaves the fragment profile uncentered. Match by raw correlation only.
one_sided <- function(libs, tracks, counts) {
  track_y <- get_tracks("frank", tracks$track)
  by_method <- lapply(names(profile_columns), function(method) {
    counts_y <- log_profile(do.call(cbind, lapply(counts, function(x)
      x[sites$source == "frank", profile_columns[[method]]])))
    scores <- cor(counts_y, track_y)
    residual <- cor(counts_y, center_sites(track_y))
    data.table(sample = rep(libs$sample, times = nrow(tracks)),
               gt = rep(libs$gt, times = nrow(tracks)),
               track = rep(tracks$track, each = nrow(libs)),
               track_gt = rep(tracks$condition, each = nrow(libs)),
               method = method, n = nrow(track_y), pearson = as.vector(scores),
               residual = as.vector(residual))
  })
  rbindlist(by_method)
}
best_tracks <- function(scores, libs) {
  ranked <- melt(scores, measure.vars = c("pearson","residual"),
                 variable.name = "type", variable.factor = FALSE)
  setorder(ranked, sample, method, type, -value)
  candidates <- ranked[, .(winner = track[1L], r = value[1L], gap = value[1L] - value[2L]),
                       by = .(sample, method, type)]
  top <- libs[, .(sample, date = collection)]
  for (metric in c("proper_pearson","proper_residual","unique_pearson","unique_residual")) {
    z <- candidates[paste(method,type,sep="_") == metric]
    idx <- match(top$sample, z$sample)
    top[, c(metric, paste0(metric,"_r"), paste0(metric,"_gap")) :=
          list(z$winner[idx], z$r[idx], z$gap[idx])]
  }
  top[, track := proper_pearson]
  stopifnot(!anyDuplicated(top$track), !anyDuplicated(registration$track))
  nominal <- registration[match(top$track, track)]
  stopifnot(all(nominal$condition == libs$gt), all(nominal$stage == libs$stage),
            all(nominal$mark == ifelse(libs$assay == "ATAC","atac","ac")))
  top[, nominal := nominal$nominal_date]
  top[, arm := as.integer(registration$arm[match(track, registration$track)])]
  top[, same_date := ifelse(libs$stage == "P12", format(date, "%y%m%d"), as.character(date)) == nominal]
  if (!all(top$same_date)) {
    print(top[!same_date])
    stop("Check library dates before using split assignments")
  }
  top
}

# 20f.3  Center both profiles within genotype ----
# Compare only within-genotype competitors to avoid credit for recognizing
# a common mutant effect. Test the same assignments on the second panel.
within_genotype <- function(libs, counts, mapping, panel, genotype) {
  use <- which(libs$gt == genotype)
  candidate <- mapping$track[use]
  ref <- center_sites(get_tracks(panel, candidate))
  parts <- lapply(names(profile_columns), function(method) {
    y <- do.call(cbind, lapply(counts[use], function(x)
      x[sites$source == panel, profile_columns[[method]]]))
    rho <- cor(center_sites(log_profile(y)), ref)
    priority <- t(apply(rho, 1L, order, decreasing = TRUE))
    expected_r <- diag(rho)
    diag(rho) <- -Inf
    data.table(panel = panel, sample = libs$sample[use], method = method, n_sites = nrow(ref),
               expected = candidate, first = candidate[priority[,1]], second = candidate[priority[,2]],
               expected_r = expected_r, next_best_r = apply(rho, 1L, max),
               matches = priority[,1] == seq_along(use), gt = genotype, assay = libs$assay[1])
  })
  rbindlist(parts)
}

residuals <- consequences <- list()
for (tag in assays) {
  meta <- libraries[assay == tag]
  chosen_mark <- if (tag == "ATAC") "atac" else "ac"
  tracks <- track_index[role == "primary" & mark == chosen_mark & stage == meta$stage[1]]
  counts <- get_counts(meta$sample)
  scores <- one_sided(meta, tracks, counts)
  mapping <- best_tracks(scores, meta)
  print(mapping[, .(sample, track, proper_pearson_r, proper_residual)])
  fwrite(scores, file.path(out, paste0(tag, "_track_match.tsv")), sep = "\t")
  fwrite(mapping, file.path(out, paste0(tag, "_mapping.tsv")), sep = "\t")
  for (panel in panels) {
    pairings <- rbindlist(lapply(c("ctrl","mut"), function(g) within_genotype(meta, counts, mapping, panel, g)))
    residuals[[paste(tag,panel)]] <- pairings
    if (panel == "frank") {
      before <- rbind(mapping[, .(sample, method = "proper", old_first = proper_residual)],
                      mapping[, .(sample, method = "unique", old_first = unique_residual)])
      consequence <- merge(pairings, before, by = c("sample","method"))
      consequence[, old_match := old_first == expected]
      consequences[[tag]] <- consequence
    }
  }
}
updated <- rbindlist(residuals)
changes <- rbindlist(consequences)
print(changes[, .(n = .N, one_sided = sum(old_match), centered = sum(matches)), by = .(assay, method)])
print(updated[, .(matched = sum(matches), n = .N, lowest = min(expected_r),
                 highest_other = max(next_best_r)), by = .(assay, panel, method)])
if (length(assays) == 3L) {
  fwrite(updated, file.path(out, "residual_mapping.tsv"), sep = "\t")
  fwrite(changes, file.path(out, "identity_consequences.tsv"), sep = "\t")
}
cat("Saved correlation matrices and matches in", out, "\n")
