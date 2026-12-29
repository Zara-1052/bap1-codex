# 06_reported_regions/historical/section_06c_peak_categories.R
# Which original adult peak-level enrichment and overlap results can be reconstructed?
# Unit: reported full-width H2AK119ub peak, or peak and adult library.
# Inputs: adult assay test files, two per-pool extracts, PI peak files,
# annotation BEDs, adult DiffBind and sample identities from 01a.
# Outputs: 06_reported_regions/historical/section102/ tables for panels a–l
# Working directory: research/R
# Rscript 06_reported_regions/historical/section_06c_peak_categories.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
early <- file.path(repos, "early-modality")
mariner <- file.path(repos, "mariner_hi-c")
assay <- file.path(early, "Results/k119ub_adult_peaks.annotation")
annotation_dir <- file.path(mariner, "biomodal/downstream/modality/mm10")
out <- "06_reported_regions/historical/section102"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cutoff <- .05
labels <- c(K119ub_Up = "K119ub Gained", K119ub_Down = "K119ub Lost", K119ub_Invariant = "Invariant")
modifications <- c(mc = "5mC", hmc = "5hmC")
libraries <- readRDS("01_measurements/tables/library_qc.rds") %>%
  filter(stage == "adult") %>% select(sample_id, condition, sex, batch)
only <- function(pattern) {
  path <- Sys.glob(pattern)
  if (length(path) != 1) stop(pattern, " has ", length(path), " matches")
  path
}

# 1. Keep every tested chromosome and the full source precision. Peak
# direction comes from the reported difference. A rounded zero in one
# extract is not a test of equality.
read_assay <- function(mark) {
  path <- only(file.path(assay,paste0("DMR_*/DMR_", mark, "_control__mutant*.bed")))
  read.delim(path, quote = "", check.names = FALSE) %>%
    transmute(chrom = paste0("chr", Chromosome), start = Start, end = End,
      annotation = Annotation, k119ub_category = unname(labels[Annotation]),
      modification = unname(modifications[mark]), delta = mod_difference,
      fold = mod_fold_change, q = dmr_qvalue, significant = q < cutoff,
      direction = if_else(delta > 0, "Hypermethylated", "Hypomethylated"),
      minus_log_q = -log10(pmax(q, 1e-300)))
}
mc <- read_assay("mc")
hmc <- read_assay("hmc")
tests <- bind_rows(mc,hmc)
summary <- tests %>% group_by(modification, k119ub_category) %>%
  summarise(total = n(), n_sig = sum(significant),
    n_hyper = sum(significant & direction == "Hypermethylated"),
    n_hypo = sum(significant & direction == "Hypomethylated"),
    pct_sig = round(100 * n_sig / total, 1), .groups = "drop")
print(summary)
write_precise(summary, file.path(out,"peak_dmr_summary.tsv"))
saveRDS(tests, file.path(out,"peak_tests.rds"))

# 2. The rounded extract includes positions without a differential test.
# Compute one average per library for the Wilcoxon comparison. Also retain
# every region where each genotype contributes at least one fraction.
extract_long <- function(mark) {
  path <- only(file.path(assay,paste0("Extract_*/Extract_", mark, "_regional-frac_*.tsv.gz")))
  suffix <- paste0("_num_", mark, "_region_frac")
  columns <- paste0(libraries$sample_id, suffix)
  x <- data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = c("", "NA"))
  x %>% select(Chromosome, Start, End, Annotation, Name, all_of(columns)) %>%
    tidyr::pivot_longer(all_of(columns), names_to = "column", values_to = "fraction") %>%
    mutate(sample_id = sub(suffix, "", column, fixed = TRUE), modification = unname(modifications[mark]),
           k119ub_category = unname(labels[Annotation])) %>%
    left_join(libraries, by = "sample_id", relationship = "many-to-one")
}
extracts <- bind_rows(extract_long("mc"), extract_long("hmc"))
by_pool <- extracts %>% filter(!is.na(fraction)) %>% group_by(k119ub_category, sample_id, modification, condition) %>%
  summarise(n = n(), mean_frac = mean(fraction), .groups = "drop")
pool_tests <- by_pool %>% group_by(k119ub_category, modification) %>%
  summarise(control = mean(mean_frac[condition == "control"]), mutant = mean(mean_frac[condition == "mutant"]),
            pvalue = wilcox.test(mean_frac[condition == "control"], mean_frac[condition == "mutant"])$p.value,
            .groups = "drop")
peak_deltas <- extracts %>% filter(!is.na(fraction)) %>%
  group_by(Chromosome, Start, End, k119ub_category, modification, condition) %>%
  summarise(mean = mean(fraction), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = condition, values_from = mean) %>%
  filter(!is.na(mutant), !is.na(control)) %>% mutate(delta = mutant - control)
plot_stats <- peak_deltas %>% group_by(modification,k119ub_category) %>%
  summarise(n = n(), mean = mean(delta), median = median(delta), .groups = "drop")
print(pool_tests)
write_precise(by_pool, file.path(out,"library_means.tsv"))
write_precise(pool_tests, file.path(out,"library_tests.tsv"))
write_precise(plot_stats, file.path(out,"extract_summary.tsv"))
write_precise(peak_deltas, file.path(out,"extract_deltas.tsv.gz"))

# 3. Join by chromosome and both full-width endpoints. Keep ratios
# strictly positive for the log2 plot. The Fold field is already log2.
peak_key <- c("chrom","start","end")
diffbind <- read.delim(file.path(mariner, "peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")) %>%
   select(chrom = Peak_Chr, start = Peak_Start, end = Peak_End, ub_fold = Fold, ub_fdr = FDR)
joint <- mc %>% select(all_of(peak_key), k119ub_category, mc_diff = delta, mc_q = q, mc_fc = fold) %>%
   inner_join(select(hmc, all_of(peak_key), hmc_diff = delta, hmc_q = q, hmc_fc = fold),
              by = peak_key, relationship = "one-to-one") %>%
   inner_join(diffbind, by = peak_key, relationship = "one-to-one") %>%
   mutate(both_sig = mc_q < cutoff & hmc_q < cutoff)
stopifnot(nrow(joint) == nrow(mc), nrow(mc) == nrow(hmc))
log_folds <- joint %>% filter(mc_fc > 0, hmc_fc > 0) %>%
   mutate(mc_log2 = log2(mc_fc), hmc_log2 = log2(hmc_fc))
fit_summary <- joint %>% group_by(k119ub_category) %>%
  summarise(n = n(), rho = cor(ub_fold,mc_diff,method = "spearman"),
     slope = unname(coef(lm(mc_diff ~ ub_fold))[2]), r2 = summary(lm(mc_diff ~ ub_fold))$r.squared,
     .groups = "drop")
print(fit_summary)
cat("Spearman across all peaks", cor(joint$ub_fold, joint$mc_diff, method = "spearman"), "\n")
fold_summary <- log_folds %>% group_by(k119ub_category) %>%
  summarise(n = n(), rho = cor(mc_log2,hmc_log2,method = "spearman"),
    up_up = sum(mc_log2 > 0 & hmc_log2 > 0), down_up = sum(mc_log2 < 0 & hmc_log2 > 0),
    down_down = sum(mc_log2 < 0 & hmc_log2 < 0), up_down = sum(mc_log2 > 0 & hmc_log2 < 0),
    .groups = "drop")
ub_quadrants <- joint %>% mutate(quadrant = case_when(
    ub_fold > 0 & mc_diff > 0 ~ "ub+/mC+", ub_fold > 0 & mc_diff < 0 ~ "ub+/mC-",
    ub_fold < 0 & mc_diff > 0 ~ "ub-/mC+", ub_fold < 0 & mc_diff < 0 ~ "ub-/mC-", TRUE ~ "zero")) %>%
  count(k119ub_category, quadrant)
write_precise(fit_summary, file.path(out,"regression.tsv"))
write_precise(fold_summary, file.path(out,"log_fold_summary.tsv"))
write_precise(ub_quadrants, file.path(out,"ub_quadrants.tsv"))
write_precise(log_folds, file.path(out,"log_folds.tsv.gz"))

# 4. The original GRanges construction used both supplied endpoints
# directly. The restored gene version adds one to each assay coordinate
# to recover GTF inclusive spans. The peak list is already one-based,
# so the genomic overlap itself needs no shift of its full peak start.
pi_files <- file.path(early, "data/PI/adult", paste0("K119ub_fullpeak_", c("up","down","invariant"), ".bed"))
peaks <- bind_rows(lapply(seq_along(pi_files), function(i) {
  x <- data.table::fread(pi_files[i], header = FALSE, select = 1:3,
                         col.names = peak_key, data.table = FALSE)
  mutate(x, k119ub_category = unname(labels[i]))
}))
region_types <- c("Gene body" = "genes", "CpG island" = "cpg_islands", "CpG shore" = "cpg_shores",
                  "CpG shelf" = "cpg_shelves", "Promoter" = "promoters", "TSS region" = "tss_region")
gr <- function(x) GenomicRanges::GRanges(x$chrom, IRanges::IRanges(x$start,x$end))
reference <- gr(peaks)
annotations <- list()
for (label in names(region_types)) {
  x <- data.table::fread(file.path(annotation_dir, paste0("gencode.vM25.mouse.",region_types[[label]],
                                                         ".annotation.bed.gz")), data.table = FALSE)
  ranges <- data.frame(chrom = paste0("chr", x$Chromosome), start = x$Start, end = x$End)
  overlaps <- GenomicRanges::countOverlaps(reference, gr(ranges)) > 0L
  annotations[[label]] <- peaks %>% mutate(hit = overlaps) %>% group_by(k119ub_category) %>%
    summarise(annotation = label, n_overlap = sum(hit), n_total = n(),
              pct_overlap = round(100 * n_overlap / n_total, 1), .groups = "drop")
  if (label == "Gene body") {
    peaks$gene_body <- overlaps
    restored <- mutate(ranges, start = start + 1L, end = end + 1L)
    peaks$restored_gene_body <- GenomicRanges::countOverlaps(reference, gr(restored)) > 0L
  }
}
joint <- left_join(joint, peaks, by = c(peak_key, "k119ub_category"), relationship = "one-to-one")
stopifnot(!anyNA(joint$gene_body))
print(table(archived = joint$gene_body, restored = joint$restored_gene_body))
write_precise(bind_rows(annotations), file.path(out,"annotation_overlap.tsv"))
write_precise(joint, file.path(out,"peak_pairs.tsv.gz"))
write_precise(filter(peaks, gene_body != restored_gene_body), file.path(out,"altered_gene_overlaps.tsv"))

# 5. For each population, test two DNA marks in two directions for each
# H2AK119ub change, against the group below cutoff. BH acts on eight
# Fisher tests at a time. Quadrants use only peaks called for both marks.
enrichment <- function(d) {
  records <- list()
  for (group in labels[1:2]) for (mark in names(modifications)) for (sign in c(1,-1)) {
    q <- d[[paste0(mark, "_q")]]
    value <- d[[paste0(mark, "_diff")]]
    event <- q < cutoff & if (sign == 1) value > 0 else value <= 0
    target <- event[d$k119ub_category == group]
    background <- event[d$k119ub_category == labels[3]]
    table <- rbind(c(sum(target), sum(!target)), c(sum(background), sum(!background)))
    test <- fisher.test(table)
    records[[length(records)+1L]] <- data.frame(modification = modifications[[mark]],
      direction = if (sign == 1) "Hypermethylated" else "Hypomethylated",
      target_category = group, target_sig = sum(target), target_total = length(target),
      bg_sig = sum(background), bg_total = length(background), OR = unname(test$estimate),
      ci_lo = test$conf.int[1], ci_hi = test$conf.int[2], pvalue = test$p.value)
  }
  bind_rows(records) %>% mutate(padj = p.adjust(pvalue, "BH"))
}
quadrants <- function(d) {
  d %>% filter(k119ub_category != "Invariant", both_sig) %>%
    mutate(quadrant = case_when(mc_diff > 0 & hmc_diff > 0 ~ "mC_up_hmC_up",
      mc_diff > 0 & hmc_diff < 0 ~ "mC_up_hmC_down",
      mc_diff < 0 & hmc_diff > 0 ~ "mC_down_hmC_up",
      mc_diff < 0 & hmc_diff < 0 ~ "mC_down_hmC_down", TRUE ~ "zero")) %>%
    count(k119ub_category, quadrant) %>%
    tidyr::pivot_wider(names_from = quadrant, values_from = n, values_fill = 0)
}
populations <- list(all = joint, genebody = filter(joint, gene_body),
  outside_genebody = filter(joint, !gene_body), restored_genebody = filter(joint, restored_gene_body),
  restored_outside = filter(joint, !restored_gene_body))
for (label in names(populations)) {
  prefix <- if (label == "all") "" else paste0(label, "_")
  odds <- enrichment(populations[[label]])
  counts <- quadrants(populations[[label]])
  cat(label, nrow(populations[[label]]), "tested peaks\n")
  print(counts)
  write_precise(odds, file.path(out, paste0(prefix,"enrichment_fisher.tsv")))
  write_precise(counts, file.path(out, paste0(prefix,"quadrant_analysis.tsv")))
}
cat("Saved historical full-peak and alternative membership calculations in", out, "\n")

# 6. Quantify the overlap change independently of any refitting. A peak
# moving into the gene set leaves the outside set at the same time.
differences <- list()
for (group in c("genebody","outside_genebody")) {
  before <- enrichment(populations[[group]])
  after <- enrichment(populations[[if (group == "genebody") "restored_genebody" else "restored_outside"]])
  key <- c("modification","direction","target_category")
  differences[[group]] <- inner_join(before, after, by = key, suffix = c("_old","_restored"),
                                      relationship = "one-to-one") %>%
    mutate(delta_OR = OR_restored - OR_old, changed = (padj_old < .05) != (padj_restored < .05))
}
comparison <- bind_rows(differences, .id = "scope")
print(comparison %>% select(scope, all_of(key), delta_OR, changed))
write_precise(comparison, file.path(out, "overlap_consequences.tsv"))
