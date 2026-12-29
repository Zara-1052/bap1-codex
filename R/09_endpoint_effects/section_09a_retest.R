# 09_endpoint_effects/section_09a_retest.R
# Which conclusions change after restoring the omitted base of each interval?
# Unit: a gene or peak by mark and age, under three eligibility definitions.
# Inputs: 07c measured and candidate counts and the paired model in 08.
# Outputs: 09_endpoint_effects/tables/*_{effects,calls,opposing,changes,enrichment}
# and changed_calls.tsv with the identity of each altered decision.
# Working directory: research/R
# Rscript 09_endpoint_effects/section_09a_retest.R

suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
})
source("shared/precision.R")
source("08_pool_models/paired_models.R")
tables <- "09_endpoint_effects/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
original <- "07_regional_counts/historical"
corrected <- "07_regional_counts/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
data.table::setDTthreads(1L)
chromosomes <- paste0("chr", 1:19)
marks <- c("mc", "hmc", "modc")
designs <- readRDS("08_pool_models/tables/designs.rds")

# 1. The effect is a difference of pool means in percentage points. The
# fitted log2 odds coefficient supplies the direction of a supported call.
estimate_change <- function(rows, mark, design) {
  pools <- rownames(design)
  yes <- as.matrix(rows[paste0(pools, "_", mark)])
  den <- as.matrix(rows[paste0(pools, "_total_c")])
  rate <- 100 * yes / den
  delta <- rowMeans(rate[, design[, "gt"] == 1]) - rowMeans(rate[, design[, "gt"] == 0])
  fit <- paired_edge(yes, den, design)
  data.frame(effect = delta, beta = fit$beta, p = fit$p, q = fit$q,
             call = ifelse(fit$q < .05, sign(fit$beta), 0L))
}

# 2. Relate the number of supported calls to *all* members of each group.
# Allow 1e-7 percentage point for numerical ties of descriptive estimates.
calls_per_group <- function(d, e, age, unit, branch, mark) {
  valid <- if (branch == "archive") d$analysis else d$eligible_mask
  data.frame(group = d$Annotation, e, valid) %>% group_by(group) %>%
    summarise(stage = age, unit = unit, family = branch, mark = mark,
        n = n(), mean_pp = mean(effect), median_pp = median(effect),
        positive = sum(effect > 1e-7), negative = sum(effect < -1e-7),
        up = sum(call == 1), down = sum(call == -1), neither = sum(call == 0),
        masked = sum(!valid), .groups = "drop")
}

# Omit each autosome with its peaks together. Hold fitted q and call
# fixed. When no event occurs in one group, the log odds interval cannot
# be computed. This is genomic sensitivity conditional on the eight pools.
peak_odds <- function(d, e, age, branch, mark) {
  valid <- if (branch == "archive") d$analysis else d$eligible_mask
  rows <- list()
  for (subset in c("all", "clean")) for (direction in c(1, -1)) {
    target <- if (direction == 1) "K119ub_Up" else "K119ub_Down"
    signed <- e$call == direction
    margins <- t(vapply(c("none", chromosomes), function(chr) {
      use <- (subset == "all" | valid) & d$chrom != chr
      gain <- use & d$Annotation == target
      ref <- use & d$Annotation == "K119ub_Invariant"
      c(sum(gain & signed), sum(gain), sum(ref & signed), sum(ref))
    }, numeric(4)))
    a <- margins[, 1]
    b <- margins[, 2] - a
    c <- margins[, 3]
    other <- margins[, 4] - c
    odds <- (a * other) / (c * b)
    half <- if (all(odds > 0 & is.finite(odds))) qt(.975, 18) * 18 / sqrt(19) * sd(log(odds[-1])) else NA_real_
    rows[[paste(subset, direction)]] <- data.frame(stage = age, family = branch, subset, mark,
      group = target, agree = margins[1,1], n = margins[1,2], ref_agree = margins[1,3], ref_n = margins[1,4],
      OR = odds[1], lo = odds[1] * exp(-half), hi = odds[1] * exp(half))
  }
  bind_rows(rows)
}

# 3. First freeze the family of reported intervals, then allow every
# newly measurable interval. A change can arise from altered signal or
# from refitting and readjustment even at an unchanged interval.
retest <- function(age, unit) {
  label <- paste(age, unit, sep = "_")
  suffix <- if (age == "P12") "_counts.tsv.gz" else "_records.tsv.gz"
  archive <- data.table::fread(file.path(original, paste0(label, suffix)), data.table = FALSE, na.strings = "NA")
  candidates <- readRDS(file.path(corrected, paste0(label, ".rds")))
  endpoints <- filter(candidates, archived)
  updated <- filter(candidates, eligible)
  stopifnot(identical(archive$source_idx, endpoints$source_idx), all(endpoints$eligible),
            identical(archive$Annotation, endpoints$Annotation),
            all(archive$chrom == endpoints$chrom & archive$start == endpoints$start & archive$end == endpoints$end))
  design <- designs[[age]]$genotype
  print(modelMatrixMeth(design))
  families <- list(archive = archive, endpoints = endpoints, updated = updated)
  summaries <- enrichment <- effects <- differences <- list()
  for (mark in marks) {
    base <- estimate_change(archive, mark, design)
    fixed <- estimate_change(endpoints, mark, design)
    full <- if (nrow(updated) == nrow(endpoints)) fixed else estimate_change(updated, mark, design)
    tests <- list(archive = base, endpoints = fixed, updated = full)
    for (branch in names(tests)) {
      key <- paste(mark, branch)
      summaries[[key]] <- calls_per_group(families[[branch]], tests[[branch]], age, unit, branch, mark)
      if (unit == "peaks")
        enrichment[[key]] <- peak_odds(families[[branch]], tests[[branch]], age, branch, mark)
    }
    j <- match(updated$row_id, endpoints$row_id)
    output <- updated %>% select(row_id, source_idx, chrom, zero_based_start, exclusive_end,
                                   Annotation, archived, edge_added)
    output$mark <- mark
    output$endpoint_call <- fixed$call[j]
    output$endpoint_q <- fixed$q[j]
    output$original_call <- base$call[j]
    output$original_q <- base$q[j]
    output$original_pp <- base$effect[j]
    effects[[mark]] <- cbind(output, full)
    added <- endpoints$edge_added
    change <- abs(fixed$effect - base$effect)
    stopifnot(all(change[!added] < 1e-10), all(full$effect[updated$archived] == fixed$effect))
    differs <- fixed$call != base$call
    retested <- full$call[updated$archived] != base$call
    differences[[mark]] <- data.frame(stage = age, unit, mark, n = nrow(base), n_edge = sum(added),
      median_abs_pp = median(change), mean_abs_pp = mean(change), max_abs_pp = max(change),
      gt_one_pp = sum(change > 1), changed_sign = sum(sign(base$effect) * sign(fixed$effect) < 0 & change > 1e-7),
      changed_calls = sum(differs), changed_calls_direct = sum(differs & added),
      changes_updated = sum(retested), changes_updated_direct = sum(retested & added))
  }

  # 4. 5mCG increases and 5hmCG decreases can coexist with a gain, a loss
  # or an unresolved change in total. Carry all three calls for each gene.
  opposing <- bind_rows(lapply(c("original_call", "endpoint_call", "call"), function(field) {
    opposite <- effects$mc[[field]] == 1 & effects$hmc[[field]] == -1
    data.frame(stage = age, unit, field, n = sum(!is.na(opposite)), opposing = sum(opposite, na.rm = TRUE),
      total_gain = sum(opposite & effects$modc[[field]] == 1, na.rm = TRUE),
      total_loss = sum(opposite & effects$modc[[field]] == -1, na.rm = TRUE))
  }))
  print(opposing)
  all <- bind_rows(effects)
  changed <- all %>% filter(archived, call != original_call)
  matching <- candidates[match(changed$row_id, candidates$row_id), ]
  changed$name <- if (unit == "genes") matching$name else matching$Annotation
  prefix <- file.path(tables, paste0(label, "_"))
  write_precise(all, paste0(prefix, "effects.tsv.gz"))
  write_precise(bind_rows(differences), paste0(prefix, "changes.tsv"))
  write_precise(bind_rows(summaries), paste0(prefix, "calls.tsv"))
  write_precise(opposing, paste0(prefix, "opposing.tsv"))
  if (unit == "peaks") write_precise(bind_rows(enrichment), paste0(prefix, "enrichment.tsv"))
  mutate(changed, stage = age, unit = unit, .before = 1)
}

# 5. Inspect the full list of q-value crossings, including indirect changes.
spec <- data.frame(age = rep(c("adult","P12"), each = 2L), unit = rep(c("genes","peaks"), 2L))
changes <- parallel::mclapply(1:4, function(i) retest(spec$age[i], spec$unit[i]),
                             mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(changes, is.data.frame, TRUE))) stop("Inspect the failed family in changes")
changed <- bind_rows(changes)
print(select(changed, stage, unit, name, mark, edge_added, original_pp, effect, original_q, q))
write_precise(changed, file.path(tables, "changed_calls.tsv"))
cat("Saved original and restored effects and summary tables in", tables, "\n")
