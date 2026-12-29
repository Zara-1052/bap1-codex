# 07_regional_counts/section_07c_recount.R
# How many CpGs and reads change when each interval regains its missing base?
# Unit: interval by pool at one age. Keep all candidate regions.
# Inputs: sections 01b/c, 06a historical test rows and 07b corrected keys.
# Outputs: tables/{adult,P12}_{genes,peaks}.rds, flow.tsv, edge_sites.tsv.gz,
# historical/*_counts.tsv.gz or *_records.tsv.gz, direct_checks.tsv and QC.
# Working directory: research/R
# Rscript 07_regional_counts/section_07c_recount.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/precision.R")
tables <- "07_regional_counts/tables"
historical <- "07_regional_counts/historical"
dir.create(historical, recursive = TRUE, showWarnings = FALSE)
libraries <- readRDS("01_measurements/tables/library_qc.rds")
chromosomes <- paste0("chr", 1:19)
marks <- c("mc", "hmc", "modc", "total_c")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
minimum_mean <- 10L
data.table::setDTthreads(1L)
read_regions <- function(label) {
  x <- data.table::fread(file.path("06_reported_regions/historical", paste0(label, ".tsv.gz")),
                          data.table = FALSE, na.strings = "NA", check.names = FALSE)
  x %>% mutate(source_idx = row_number() - 1L) %>% filter(autosome)
}

# 1. Select sites before summing within intervals. A library with depth
# below ten can contribute. Never replace the depth with num_total.
regional_calls <- function(stage, chr) {
  raw <- read_counts(stage, chr)
  pos <- read_sites(chr)$pos
  depth <- raw[, , "num_modC"] + raw[, , "num_C"]
  take <- rowMeans(depth) >= minimum_mean
  ids <- colnames(depth)
  stopifnot(identical(ids, libraries$sample_id[libraries$stage == stage]))
  calls <- raw[take, , 1:4, drop = FALSE]
  calls[, , 4] <- depth[take, ]
  dimnames(calls)[[3]] <- marks
  list(pos = pos[take], calls = calls)
}
example <- regional_calls("P12", "chr19")
gene <- read_regions("P12_genes") %>% filter(chrom == "chr19") %>% slice(1)
inside <- example$pos >= gene$start & example$pos < gene$end
cat(gene$name, sum(inside), "historical CpGs. Per-pool totals\n")
print(apply(example$calls[inside, , , drop = FALSE], c(2, 3), sum))

# 2. All regions on one chromosome share the same site definition. A
# zero prefix makes [start,end) a subtraction between two cumulative sums.
# Check every changed entry against the actual additional cytosine.
recount_chromosome <- function(chr, stage, candidates) {
  data <- regional_calls(stage, chr)
  pos <- data$pos
  counts <- data$calls
  # One row per CpG. Within a pool, columns are m, hm, total modified,
  # and usable cytosines. This explicit order is also used for exports.
  sample_ids <- dimnames(counts)[[2]]
  cells <- matrix(aperm(counts, c(1, 3, 2)), nrow = length(pos))
  colnames(cells) <- as.vector(outer(marks, sample_ids, function(field, id) paste(id, field, sep = "_")))
  running <- rbind(0, apply(cells, 2, function(v) cumsum(as.numeric(v))))
  tot <- grep("_total_c$", colnames(cells))
  rows <- direct_checks <- list()
  for (unit in c("genes", "peaks")) {
    x <- candidates[[unit]]
    x <- x[x$chrom == chr, ]
    old <- site_bounds(pos, x$start, x$end)
    new <- site_bounds(pos, x$zero_based_start, x$exclusive_end)
    original <- running[old$right + 1L, , drop = FALSE] - running[old$left + 1L, , drop = FALSE]
    restored <- running[new$right + 1L, , drop = FALSE] - running[new$left + 1L, , drop = FALSE]
    edge <- if (unit == "genes") x$end else x$zero_based_start
    i <- match(edge, pos)
    added <- !is.na(i)
    stopifnot(all((new$n - old$n) == as.integer(added)),
              all(restored[added, ] - original[added, ] == cells[i[added], ]),
              all(restored[!added, ] == original[!added, ]))
    x$original_sites <- old$n
    x$corrected_sites <- new$n
    x$min_depth_original <- matrixStats::rowMins(original[, tot])
    x$min_depth_corrected <- matrixStats::rowMins(restored[, tot])
    x$newly_testable <- !x$archived & x$min_depth_corrected > 0
    x$edge_added <- added
    x$eligible <- x$min_depth_corrected > 0
    stopifnot(all((x$min_depth_original > 0) == x$archived), all(x$eligible[x$archived]))
    rows[[unit]] <- list(corrected = cbind(x, as.data.frame(restored, check.names = FALSE)),
                         historical = cbind(x[c("row_id", "original_sites")], as.data.frame(original, check.names = FALSE)),
                         added = data.frame(row_id = x$row_id[added], chrom = x$chrom[added], position = edge[added],
                                            cells[i[added], , drop = FALSE], check.names = FALSE))
    # Replay the original sampling unit and seeds. This checks ten
    # intervals per panel without using any running sums.
    np <- reticulate::import("numpy", convert = FALSE)
    seed <- (if (stage == "P12") 9261L else 6381L) + as.integer(sub("chr", "", chr))
    rng <- np$random$default_rng(seed)
    examined <- which(x$archived)
    draw <- as.integer(reticulate::py_to_r(rng$choice(length(examined), 10L, replace = FALSE)))
    j <- examined[draw + 1L]
    actual <- t(vapply(j, function(k) {
      use <- pos >= x$start[k] & pos < x$end[k]
      colSums(cells[use, , drop = FALSE])
    }, numeric(ncol(cells))))
    if (any(actual != original[j, ])) stop("Direct count failure ", stage, " ", chr, " ", unit)
    direct_checks[[unit]] <- data.frame(stage, chrom = chr, unit, grid = length(pos),
                source_idx = x$source_idx[j], tested = ncol(cells), max_abs = max(abs(actual - original[j, ])))
  }
  cat(stage, chr, length(pos), "eligible CpGs\n")
  list(data = rows, direct = bind_rows(direct_checks))
}

# 3. The historical population conditions on the released tests, including
# masked regions. Check the published P12 effects and keep every discrepancy
# at adult genes rather than forcing the two releases to agree.
comparison <- function(prior, counts, stage, unit, ids, grid) {
  stopifnot(nrow(prior) == nrow(counts))
  den <- as.matrix(counts[paste0(ids, "_total_c")])
  n <- counts$original_sites
  depth <- rowMeans(den) / n
  keep <- c("source_idx","chrom","start","end","Annotation","name","analysis","num_contexts",
            "mean_coverage","mc_delta","hmc_delta","mc_p","hmc_p","mc_q","hmc_q")
  out <- prior[keep]
  actual <- counts[setdiff(names(counts), c("row_id", "original_sites"))]
  stopifnot(all(den > 0), all(n > 0))
  if (stage == "adult") {
    out$unit <- unit
    out$new_sites <- n
    out$new_depth <- depth
  }
  summary <- lapply(chromosomes, function(chr) {
    ix <- which(prior$chrom == chr)
    info <- data.frame(chrom = chr, unit, n = length(ix), ngrid = grid[match(chr, chromosomes)],
      site_disagreement = sum(n[ix] != prior$num_contexts[ix]),
      coverage_disagreement = sum(abs(depth[ix] - prior$mean_coverage[ix]) >
                                    1e-8 * (1 + abs(prior$mean_coverage[ix]))))
    for (mark in c("mc", "hmc")) {
      columns <- paste0(ids, "_", mark)
      y <- as.matrix(actual[ix, columns]) / den[ix, ]
      delta <- rowMeans(y[, 5:8]) - rowMeans(y[, 1:4])
      error <- abs(delta - prior[[paste0(mark, "_delta")]][ix])
      info[[paste0(mark, "_diff")]] <- sum(error > 1e-8)
      info[[paste0(mark, "_max_pp")]] <- 100 * max(error)
      info[[paste0(mark, "_mean_pp")]] <- 100 * mean(error)
      info[[paste0(mark, "_RMSE_pp")]] <- 100 * sqrt(mean(error^2))
      info[columns] <- as.list(colSums(abs(y - as.matrix(prior[ix, columns])) > .000501))
    }
    info
  })
  for (mark in c("mc", "hmc")) {
    y <- as.matrix(actual[paste0(ids, "_", mark)]) / den
    control <- rowMeans(y[, 1:4])
    mutant <- rowMeans(y[, 5:8])
    if (stage == "P12") {
      stopifnot(all(prior$num_contexts == n), all(abs(depth - prior$mean_coverage) <= 1e-8 * (1 + prior$mean_coverage)),
        all(abs(control - prior[[paste0(mark, "_ctrl")]]) < 1e-9),
        all(abs(mutant - prior[[paste0(mark, "_mut")]]) < 1e-9),
        all(abs(mutant - control - prior[[paste0(mark, "_delta")]]) < 1e-9),
        max(abs(y - as.matrix(prior[paste0(ids, "_", mark)]))) <= .000501)
    } else out[[paste0("new_", mark, "_delta")]] <- mutant - control
  }
  list(table = cbind(out, actual), summary = bind_rows(summary))
}

# 4. The complete release family and restored family differ only when an
# endpoint adds the first qualifying site. Save the previously untested
# intervals too so a reader can check every exclusion.
all_flow <- all_edges <- direct <- list()
for (age in c("P12", "adult")) {
  samples <- filter(libraries, stage == age) %>% select(sample_id, stage, condition, sex, batch)
  stopifnot(all(samples$condition == rep(c("control", "mutant"), each = 4)))
  data.table::fwrite(samples, file.path(tables, paste0(age, "_samples.tsv")), sep = "\t")
  candidates <- list(genes = readRDS(file.path(tables, paste0(age, "_genes_keys.rds"))),
                     peaks = readRDS(file.path(tables, paste0(age, "_peaks_keys.rds"))))
  reads <- parallel::mclapply(chromosomes, recount_chromosome, stage = age, candidates = candidates,
                             mc.cores = workers, mc.preschedule = FALSE)
  bad <- which(!vapply(reads, is.list, TRUE))
  if (length(bad)) stop(age, chromosomes[bad[1]], reads[[bad[1]]])
  direct[[age]] <- bind_rows(lapply(reads, "[[", "direct"))
  grid <- vapply(reads, function(r) r$direct$grid[1], 0)
  summaries <- list()
  for (kind in names(candidates)) {
    label <- paste(age, kind, sep = "_")
    pieces <- lapply(reads, function(x) x$data[[kind]])
    restored <- bind_rows(lapply(pieces, "[[", "corrected")) %>% arrange(row_id)
    original <- bind_rows(lapply(pieces, "[[", "historical")) %>% arrange(row_id)
    all_edges[[label]] <- bind_rows(lapply(pieces, "[[", "added"))
    old <- read_regions(label)
    stopifnot(identical(restored$source_idx[restored$archived], old$source_idx),
              identical(original$row_id, restored$row_id))
    check <- comparison(old, original[restored$archived, ], age, kind, samples$sample_id, grid)
    summaries[[kind]] <- check$summary
    saveRDS(restored, file.path(tables, paste0(label, ".rds")))
    suffix <- if (age == "adult") "_records.tsv.gz" else "_counts.tsv.gz"
    write_precise(check$table, file.path(historical, paste0(label, suffix)))
    all_flow[[label]] <- restored %>% group_by(category = Annotation, archived) %>%
      summarise(stage = age, unit = kind, n = n(), original_sites = sum(original_sites > 0),
        original_covered = sum(min_depth_original > 0), edge_added = sum(edge_added),
        new_covered = sum(eligible), added_by_edge = sum(min_depth_original == 0 & eligible),
        unmasked = sum(eligible & eligible_mask), .groups = "drop")
    cat(label, "eligible", sum(restored$eligible), "new", sum(restored$newly_testable), "\n")
  }
  qc <- bind_rows(summaries)
  if (age == "P12") {
    qc <- qc %>% transmute(chrom, panel = unit, n, sites = n - site_disagreement, direct = 10L,
                           path = file.path("01_measurements/counts/P12", paste0(chrom, ".rds")), CG = ngrid)
  }
  data.table::fwrite(qc, file.path(tables, if (age == "P12") "P12_agreement.tsv" else "adult_release_check.tsv"),
                     sep = "\t")
}
flow <- bind_rows(all_flow)
print(flow, n = Inf)
data.table::fwrite(flow, file.path(tables, "flow.tsv"), sep = "\t")
data.table::fwrite(bind_rows(all_edges, .id = "panel"), file.path(tables, "edge_sites.tsv.gz"),
                   sep = "\t", na = "NA")
data.table::fwrite(bind_rows(direct), file.path(tables, "direct_checks.tsv"), sep = "\t")
cat("Saved original counts in", historical, "and corrected records in", tables, "\n")
