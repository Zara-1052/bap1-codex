# 40_spatial/section_40b_paired_estimates.R
# Is the genotype contrast stronger at peak centers or in flanking DNA?
# Unit: one peak within a library, then one library mean per selected set.
# Inputs: 40a disjoint bands and metadata. Outputs: 40_spatial/tables/
# paired_{estimates,libraries,signs,sample_pairs}.tsv. The floating-point
# historical calculations go to historical/ alongside a list of altered signs.
# Working directory: research/R
# Rscript 40_spatial/section_40b_paired_estimates.R

source("40_spatial/center_and_flanks.R")
panels <- "40_spatial/panels"
tables <- "40_spatial/tables"
historical <- "40_spatial/historical"
minimum <- 30L
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))

# 1. Inspect the motivating ATAC comparison. Holding the selected peaks
# fixed allows a within-library contrast before comparing the two groups.
a <- readRDS(file.path(panels, "atac_metadata.rds"))
pp <- readRDS(file.path(panels, "atac_percent.rds"))
i <- which(a$selected & a$direction == "loss")
peak_diff <- pp$core$hmc[i, ] - pp$flank$hmc[i, ]
by_pool <- colMeans(peak_diff)
print(data.frame(sample_id = sample_ids, center_less_flank = by_pool, row.names = NULL))
print(age_contrast(by_pool))

# 2. Repeat on the originally defined sensitivity sets. A named subset
# can overlap another. These are alternative restrictions of the same data.
sensitivity_sets <- function(m) {
  primary <- m$selected
  distal <- primary & m$tss_dist > 2000 & !m$cgi
  list(primary = primary, more_CpGs = primary & m$n_core >= 3 & m$n_flank >= 6,
      distal = distal, distal_no_ctcf = distal & !m$ctcf_peak & !m$ctcf_motif,
      proximal = primary & m$tss_dist <= 2000, marked_enhancer = primary & m$wt_active_enh,
      outside_genes = primary & !m$protein_body, inside_genes = primary & m$protein_body,
      CpG_island = primary & m$cgi, no_chr6_8 = primary & !m$chrom %in% c("chr6","chr8"),
      abs_Fold_0.5_loss = primary & abs(m$Fold) >= .5 & m$direction == "loss",
      abs_Fold_0.5_gain = primary & abs(m$Fold) >= .5 & m$direction == "gain",
      isolated = primary & m$isolated)
}

# The earlier version subtracted window totals at the stored precision.
# The revision recovered integer thousandths and rounded contrasts to
# 1e-7 percentage point before recording their signs.
sign_inputs <- function(values, revised) {
  contrast <- function(y) {
    delta <- changes(four_groups(y))[, "adult"]
    pair <- y[, 13:16, drop = FALSE] - y[, 9:12, drop = FALSE]
    if (revised) {
      delta <- round(delta * 1e7) / 1e7
      pair <- round(pair * 1e7) / 1e7
    }
    cbind(delta, batch1 = (pair[,1] + pair[,3])/2, batch2 = (pair[,2] + pair[,4])/2)
  }
  list(core = lapply(values$core, contrast), flank = lapply(values$flank, contrast))
}
joint_signs <- function(input, rows, mark) {
  a <- input$core[[mark]][rows, ]
  b <- input$flank[[mark]][rows, ]
  c <- a[, "delta"]
  f <- b[, "delta"]
  m <- input$core$mc[rows, "delta"]
  h <- input$core$hmc[rows, "delta"]
  data.frame(core_up_flank_down = sum(c > 0 & f < 0),
     core_down_flank_up = sum(c < 0 & f > 0), both_up = sum(c > 0 & f > 0),
     both_down = sum(c < 0 & f < 0),
     opposed_both_batches_up_down = sum(a[,2] > 0 & a[,3] > 0 & b[,2] < 0 & b[,3] < 0),
     opposed_both_batches_down_up = sum(a[,2] < 0 & a[,3] < 0 & b[,2] > 0 & b[,3] > 0),
     core_greater = sum(c > f), core_greater_both_batches = sum(a[,2] > b[,2] & a[,3] > b[,3]),
     core_smaller_both_batches = sum(a[,2] < b[,2] & a[,3] < b[,3]),
     core_mc_hmc_up = sum(m > 0 & h > 0), core_mc_hmc_down = sum(m < 0 & h < 0))
}

# 3. Keep the count of all 16 control-by-mutant comparisons distinct from
# the number of independent pools. Only the library regression supplies
# the reported pool intervals here.
summarize_panel <- function(assay, revised) {
  m <- readRDS(file.path(panels, paste0(assay, "_metadata.rds")))
  values <- if (revised) readRDS(file.path(panels, paste0(assay, "_percent.rds"))) else
    readRDS(file.path(historical, paste0(assay, "_floating.rds")))
  subsets <- sensitivity_sets(m)
  signs <- sign_inputs(values, revised)
  estimates <- concordance <- comparisons <- libraries <- list()
  for (group in sort(unique(m$direction))) for (subset in names(subsets)) {
    selected <- which(subsets[[subset]] & m$direction == group)
    if (length(selected) < minimum) next
    header <- data.frame(assay, group, subset, n = length(selected))
    for (mark in marks) {
      core <- values$core[[mark]][selected, , drop = FALSE]
      flank <- values$flank[[mark]][selected, , drop = FALSE]
      stopifnot(all(is.finite(core)), all(is.finite(flank)))
      concordance[[paste(group,subset,mark)]] <- data.frame(header, mark, joint_signs(signs, selected, mark))
      regions <- list(core = core, flank = flank, core_minus_flank = core - flank)
      for (region in names(regions)) {
        id <- paste(group, subset, mark, region)
        mean_pool <- colMeans(regions[[region]])
        group_means <- four_groups(matrix(mean_pool, nrow = 1))
        fit <- age_contrast(mean_pool)
        estimates[[id]] <- data.frame(header, region, mark, as.list(setNames(as.numeric(group_means), groups)), fit)
        pair <- outer(mean_pool[13:16], mean_pool[9:12], "-")
        comparisons[[id]] <- data.frame(header, region, mark,
             batch1 = mean(mean_pool[c(13,15)]) - mean(mean_pool[c(9,11)]),
             batch2 = mean(mean_pool[c(14,16)]) - mean(mean_pool[c(10,12)]),
             minimum_pair = min(pair), maximum_pair = max(pair), n_positive_pairs = sum(pair > 0),
             n_negative_pairs = sum(pair < 0))
        if (subset == "primary") libraries[[id]] <- data.frame(header, region, mark,
          metadata[c("sample_id","stage","condition")], value = mean_pool, row.names = NULL)
      }
    }
  }
  combine <- function(rows) dplyr::bind_rows(rows)
  list(estimates = combine(estimates), libraries = combine(libraries), sample_pairs = combine(comparisons),
       signs = combine(concordance), by_locus = signs)
}
# 4. Quantify the signed changes attributable solely to rounding. Keep
# every affected locus, including the cases that become exact ties.
two_versions <- function(assay) {
  first <- summarize_panel(assay, FALSE)
  fixed <- summarize_panel(assay, TRUE)
  meta <- readRDS(file.path(panels, paste0(assay, "_metadata.rds")))
  changed <- list()
  for (mark in marks) {
    a <- first$by_locus$core[[mark]][,1]
    b <- first$by_locus$flank[[mark]][,1]
    c <- fixed$by_locus$core[[mark]][,1]
    d <- fixed$by_locus$flank[[mark]][,1]
    j <- which(meta$selected & (sign(a) != sign(c) | sign(b) != sign(d)))
    if (length(j)) changed[[mark]] <- data.frame(assay, mark, meta[j, c("row","chrom","center","direction")],
      old_core = a[j], old_flank = b[j], core = c[j], flank = d[j])
  }
  first$by_locus <- fixed$by_locus <- NULL
  cat(assay, nrow(fixed$estimates), "estimates\n")
  list(earlier = first, revised = fixed, changed = dplyr::bind_rows(changed))
}
paired <- parallel::mclapply(assays, two_versions, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(paired, is.list, TRUE))) stop("Inspect the failed assay in paired")
for (branch in c("earlier","revised")) {
  folder <- if (branch == "revised") tables else historical
  for (type in c("estimates","libraries","sample_pairs","signs")) {
    combined <- dplyr::bind_rows(lapply(paired, function(x) x[[branch]][[type]]))
    write_precise(combined, file.path(folder, paste0("paired_",type,".tsv")))
  }
}
changes_at_ties <- dplyr::bind_rows(lapply(paired, "[[", "changed"))
write_precise(changes_at_ties, file.path(historical, "changed_signs.tsv"))
print(subset(changes_at_ties, assay == "atac" & direction == "loss" & mark == "hmc"))
cat("Saved revised tables in", tables, "and first-pass estimates in", historical, "\n")
