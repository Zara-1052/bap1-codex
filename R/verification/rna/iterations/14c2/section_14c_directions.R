# 14_perturbations/section_14c_directions.R
# Do the transcripts selected by each knockdown change in the same direction
# in Bap1 mutant cerebellum? How much does transcript mapping matter?
# Unit    One autosomal gene at one age, with 5 Mb genomic blocks for uncertainty
# Inputs  10a, 10d and 10e RNA estimates, four 14b gene lists
# Outputs 14_perturbations/tables/selected_* and figures/14c_brd4_mapping.pdf
# From research/R run   Rscript 14_perturbations/section_14c_directions.R

suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("14_perturbations/gene_comparisons.R")
rna <- "10_rna/tables"
out <- "14_perturbations/tables"
figures <- "14_perturbations/figures"
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
autosomes <- paste0("chr",1:19)
block_width <- 5000000
focus_panel <- "brd4_loss"
minimum_control <- 10
read_rna <- function(file) read.delim(file.path(rna, file), check.names = FALSE, quote = "")
write_panel <- function(d, name) {
  readr::write_tsv(d, file.path(out, name), num_threads = 1, na = "")
  cat(sprintf("%s/%s   %d rows\n", out, name, nrow(d)))
}

# 14c.1  Recover the control expression denominator at each age
# Adult TE expression uses the seven unadjusted normalized controls. Early
# Salmon expression uses five adjusted controls identified by run accession.
# In both cohorts, compare to the adjusted DESeq2 log2(mutant/control) effect.
adult_counts <- read_rna("adult_te_genes.tsv")
ctrl_adult <- grep("^normalized_RNAseqLateCtrl", names(adult_counts), value = TRUE)
stopifnot(length(ctrl_adult) == 7L)
adult_baseline <- data.frame(gene_id = adult_counts$gene_id,
                             baseline = rowMeans(adult_counts[ctrl_adult]))
adult_effects <- read_rna("adult_te_age_sex_adjusted_genes.tsv") %>%
  left_join(adult_baseline, by = "gene_id", relationship = "one-to-one") %>%
  mutate(stage = "adult")
libraries <- read_rna("public_rnaseq_biology.tsv")
ctrl_early <- filter(libraries, stage == "p12", condition == "ctrl")$accession
early_counts <- read_rna("salmon_p12_adjusted_normalized_counts.tsv")
stopifnot(length(ctrl_early) == 5L)
early_baseline <- data.frame(gene_id = early_counts$gene_id,
                             baseline = rowMeans(early_counts[ctrl_early]))
early_effects <- read_rna("salmon_p12_adjusted_genes.tsv") %>%
  left_join(early_baseline, by = "gene_id", relationship = "one-to-one") %>%
  mutate(stage = "p12")
effects <- bind_rows(adult_effects, early_effects) %>%
  transmute(stage, gid = gene_id_unversioned, symbol = gene_symbol, chrom, start, end,
            length = end - start, block = paste0(chrom, ":", floor((start + end) / 2 / block_width)),
            baseline, bap1 = log2FoldChange, se = lfcSE, q = padj, biotype)
stopifnot(!anyDuplicated(effects[c("stage","gid")]), all(effects$length > 0))
write_panel(effects, "bap1_effects.tsv.gz")

# 14c.2  Work through the adult Brd4 long-loss figure
# Use the M11 locus-contained version. This is the authors' long-transcript
# list, not a new 100 kb filter on the M10 annotation. The broader Brd4 list
# in Table 3 is the distinct "brd4" panel.
variants <- c(verified = "_verified", parent_id = "_parent_id", strict = "_strict", historical = "")
gene_sets <- lapply(variants, function(suffix) {
  read.delim(file.path(out, paste0("published_gene_sets", suffix, ".tsv")),
             quote = "", na.strings = c("", "NA"))
})
selected_panel <- filter(gene_sets$verified, panel == focus_panel)
adult_population <- filter(effects, stage == "adult") %>%
  left_join(selected_panel, by = "gid", relationship = "one-to-one") %>%
  mutate(exclusion = case_when(!chrom %in% autosomes ~ "outside autosomes",
                               !is.finite(bap1) ~ "no finite effect",
                               is.na(baseline) | baseline < minimum_control ~ "low or missing control",
                               TRUE ~ "eligible"))
print(count(adult_population, exclusion))
eligible_adult <- filter(adult_population, exclusion == "eligible")
excluded_adult <- filter(adult_population, exclusion != "eligible")
write_panel(adult_population, "brd4_adult_eligibility.tsv.gz")

# The loss direction reverses the sign of the Bap1 coefficient. This puts
# concordant losses above zero. Unlisted genes supply the background. Genes
# listed with the opposite direction or a conflict contribute to neither arm.
comparison <- compare_direction(eligible_adult, "loss", long_genes = FALSE)
adult_selected <- filter(comparison$genes, selected)
adult_background <- filter(comparison$genes, !selected)
print(with(comparison$genes, table(selected, concordant = signed_effect > 0)))
print(comparison$fit$terms["selected", ])
print(head(comparison$design))
print(filter(adult_population, symbol %in% c("Ralyl","Gm38112","A930011G23Rik","RP23-253I14.4")) %>%
        select(symbol, gid, direction, baseline, bap1, exclusion))

# 14c.3  Distinguish the loss/gain test from a correlation of measured effects
# Figure-only memberships lack an RNA fold change. Keep their direction in
# the selected group and exclude them when a numerical effect is needed.
effect_correlations <- function(x) {
  available <- filter(x, direction %in% c("loss","gain"), is.finite(published_effect), is.finite(bap1))
  groups <- list(all = available, loss = filter(available, published_effect < 0),
                 gain = filter(available, published_effect > 0))
  bind_rows(lapply(names(groups), function(group) {
    genes <- groups[[group]]
    if (nrow(genes) < 5L) return(NULL)
    data.frame(group, n = nrow(genes), pearson = cor(genes$published_effect, genes$bap1),
               spearman = cor(genes$published_effect, genes$bap1, method = "spearman"))
  }))
}
print(effect_correlations(eligible_adult))

# Quantify direction calls in each group and attach the same adjusted
# selected-minus-unlisted estimate to both rows. The latter is conditional
# on the observed cohort. Individual-library comparisons follow in 14d.
direction_summary <- function(comparison) {
  term <- comparison$fit$terms["selected", ]
  groups <- list(selected = comparison$genes$selected, other_not_listed = !comparison$genes$selected)
  bind_rows(lapply(names(groups), function(population) {
    genes <- comparison$genes[groups[[population]], ]
    y <- genes$signed_effect
    significant <- !is.na(genes$q) & genes$q < .05
    data.frame(population, n = length(y), mean_signed = mean(y), median_signed = median(y),
               n_concordant = sum(y > 0), n_opposite = sum(y < 0),
               n_nearzero = sum(abs(y) < .1), n_concordant_large = sum(y >= .25),
               n_opposite_large = sum(y <= -.25), n_concordant_fdr05 = sum(y > 0 & significant),
               n_opposite_fdr05 = sum(y < 0 & significant), median_gene_length = median(genes$length),
               median_baseline = median(genes$baseline), conditional_difference = term$estimate,
               conditional_ci_low = term$low, conditional_ci_high = term$high,
               clusters = comparison$fit$blocks)
  }))
}
print(direction_summary(comparison))

# 14c.4  Revisit the same contrast after each change in transcript assignment
# Save both arms and all design columns so a particular ID can be followed
# from the transcript evidence to the fitted coefficient.
focus <- list()
focus_members <- list()
for (variant in names(gene_sets)) {
  genes <- filter(gene_sets[[variant]], panel == focus_panel)
  population <- select(eligible_adult, all_of(names(effects))) %>%
    left_join(genes, by = "gid", relationship = "one-to-one")
  fit <- compare_direction(population,"loss", long_genes = FALSE)
  focus[[variant]] <- direction_summary(fit)
  focus_members[[variant]] <- select(fit$genes, gid, symbol, block, baseline, bap1, q,
                                    signed_effect, selected, length_bin, expression_bin)
  full_design <- cbind(fit$genes["gid"], as.data.frame(fit$design))
  write_panel(full_design, paste0("brd4_adult_design_",variant,".tsv.gz"))
}
membership <- bind_rows(focus_members, .id = "variant")
changed <- membership %>%
  group_by(gid) %>% filter(n_distinct(selected) > 1 | n() != length(variants)) %>% ungroup()
write_panel(membership, "brd4_adult_membership.tsv.gz")
write_panel(changed, "brd4_adult_changed_membership.tsv")
version_summary <- bind_rows(focus, .id = "variant")
print(select(version_summary, variant, population, n, n_concordant, mean_signed, conditional_difference))
write_panel(version_summary, "brd4_adult_versions.tsv")
figure_rows <- filter(version_summary, population == "selected") %>%
  mutate(variant = factor(variant, levels = c("strict","verified","parent_id","historical"),
                          labels = c("Strict agreement","M11 locus contained","M11 parent sensitivity",
                                     "Historical M10")),
         label = sprintf("%d of %d decline", n_concordant, n))
write_panel(figure_rows, "brd4_adult_plot.tsv")
mapping_plot <- ggplot(figure_rows, aes(conditional_difference, variant)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_errorbar(aes(xmin = conditional_ci_low, xmax = conditional_ci_high),
                orientation = "y", width = .14, colour = "#267175") +
  geom_point(size = 2.8, colour = "#164F58") +
  geom_text(aes(x = .02, label = label), hjust = 0, size = 3.6) +
  labs(title = "Genes from the Brd4 long-loss panel decline more in adult mutants",
       subtitle = "Adjusted for expression and length. Intervals use 5 Mb blocks.",
       x = "Excess decrease in selected genes, log2 units (95% interval)", y = NULL) +
  theme_minimal(base_size = 12) + theme(panel.grid.major.y = element_blank())
ggsave(file.path(figures,"14c_brd4_mapping.pdf"), mapping_plot, width = 9, height = 4.1,
       device = cairo_pdf)

# 14c.5  Apply both tests to all panels, stages and control thresholds
# Grouping by panel also keeps the two source types distinct because no
# name is shared. Skip comparisons with fewer than three genes in either arm.
panel_estimates <- function(sets) {
  results <- correlations <- list()
  for (label in unique(sets$panel)) {
    panel_rows <- filter(sets, panel == label)
    stopifnot(n_distinct(panel_rows$panel_type) == 1L)
    for (age_group in c("adult","p12")) {
      at_age <- filter(effects, stage == age_group, chrom %in% autosomes, is.finite(bap1)) %>%
        left_join(panel_rows, by = "gid", relationship = "one-to-one")
      for (cutoff in c(10,50)) {
        eligible <- filter(at_age, baseline >= cutoff)
        measured <- effect_correlations(eligible)
        if (nrow(measured)) correlations[[length(correlations) + 1L]] <-
          data.frame(stage = age_group, panel = label, threshold = cutoff, measured)
        for (sign in c("loss","gain")) for (long_only in c(FALSE, TRUE)) {
          test <- compare_direction(eligible, sign, long_only)
          if (is.null(test)) next
          results[[length(results) + 1L]] <- data.frame(stage = age_group, panel = label,
            direction = sign, threshold = cutoff, long_genes = long_only, direction_summary(test))
        }
      }
    }
  }
  list(direction = bind_rows(results), correlation = bind_rows(correlations))
}
for (variant in names(variants)) {
  estimates <- panel_estimates(gene_sets[[variant]])
  suffix <- variants[[variant]]
  write_panel(estimates$direction, paste0("selected_direction_metrics",suffix,".tsv"))
  write_panel(estimates$correlation, paste0("selected_correlations",suffix,".tsv"))
}

# Historical joins expand a gene once per stage and once per selected list.
# They preserve the starting point of the original transcript audit.
candidates <- c("Etv1","Bap1","Brd4","Top1","Top2b","Zic1","Zic2","Eomes",
                "Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Slc2a3","Slc23a2",
                "Slc23a1","Slc8a1","Rims1","Ubash3b","Pld5","Grin2c","Gabra6",
                "Neurod1","Barhl1","Cbln1","Cbln3","Cntnap5a","Nkain3","Bdnf",
                "Hdac11","Ldlrad3","Gpr176","Mki67","Gli2","Top2a","Cdk1")
historical_associations <- left_join(gene_sets$historical, effects, by = "gid",
                                     relationship = "many-to-many")
historical_candidates <- filter(effects, symbol %in% candidates) %>%
  left_join(gene_sets$historical, by = "gid", relationship = "many-to-many")
write_panel(historical_associations, "published_gene_bap1_effects.tsv.gz")
write_panel(historical_candidates, "candidate_selected_effects.tsv")
