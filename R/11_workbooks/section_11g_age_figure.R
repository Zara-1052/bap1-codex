# 11_workbooks/section_11g_age_figure.R
# Does the age contrast depend on the number of tests called or the size
# of the genotype effect that recurs across different groups?
# Unit    RNA call count per fit, interaction per gene, product per group pair
# Inputs  10d joint genotype estimates, 10f equal-size refits, 11f products
# Outputs 11_workbooks/tables/{call_summary,interactions,age_figure_*}.tsv and
#         11_workbooks/figures/11g_rna_comparison.pdf
# From research/R in cleave run   Rscript 11_workbooks/section_11g_age_figure.R

suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
rna <- Sys.getenv("RNA_MODEL_DIR","10_rna/tables")
equal <- Sys.getenv("RNA_EQUAL_DIR","10_rna/equal_samples")
out <- if (rna == "10_rna/tables") "11_workbooks/tables" else file.path(dirname(rna),"age")
fig <- if (rna == "10_rna/tables") "11_workbooks/figures" else file.path(out,"figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, name) {
  readr::write_tsv(x, file.path(out, paste0(name, ".tsv")), num_threads = 1)
  cat(sprintf("%s   %d rows\n", name, nrow(x)))
}
common <- read.delim(file.path(equal, "common_counts.tsv"))$gene_id
calls <- read.delim(file.path(equal, "equal_n.tsv"))
estimates <- read.delim(file.path(out, "cross_products.tsv"))
products <- read.delim(file.path(out, "cross_strata.tsv"))

# 11g.1  Count how often the adult subsets exceed the early estimate
# Every adult subset shares some mice with every other adult subset.
# Use their range to describe sensitivity, with no independence assumption.
call_summary <- calls %>%
  mutate(subset_fit = startsWith(id, "adult_")) %>%
  group_by(family = scope, cut = criterion, model) %>%
  summarise(early = n[id == "early"], adult = n[id == "adult"],
            minimum = min(n[subset_fit]), median = median(n[subset_fit]),
            maximum = max(n[subset_fit]), adult_bigger = sum(n[subset_fit] > early),
            same = sum(n[subset_fit] == early), smaller = sum(n[subset_fit] < early), .groups = "drop")
stopifnot(all(with(call_summary, adult_bigger + same + smaller == 21)))
print(filter(call_summary, model == "adjusted"))
write_tsv(call_summary,"call_summary")

# 11g.2  A gene-level interaction directly tests a difference in response
# Count directions only after the interaction selection. An opposite pair
# of estimates need not establish a reversal in both biological effects.
interactions <- list()
for (model in c("adjusted","unadjusted")) {
  load_fit <- function(label) read.delim(file.path(rna,paste0("salmon_joint_",model,"_",label,".tsv")))
  test <- load_fit("genotype_age_interaction")
  early_effects <- load_fit("early_genotype")
  adult_effects <- load_fit("adult_genotype")
  stopifnot(identical(test$gene_id,early_effects$gene_id),identical(test$gene_id,adult_effects$gene_id))
  for (scope in c("all","common")) {
    family <- if (scope == "all") test$in_model else test$gene_id %in% common
    tested <- family & is.finite(test$padj)
    selected <- tested & test$padj < .05
    a <- adult_effects$log2FoldChange[selected]
    e <- early_effects$log2FoldChange[selected]
    interactions[[length(interactions)+1L]] <- data.frame(model, scope, n = sum(family),
      tested = sum(tested), called = sum(selected), larger_in_adult = sum(abs(a) > abs(e)),
      larger_in_early = sum(abs(a) < abs(e)), opposite = sum(a*e < 0))
  }
}
print(bind_rows(interactions))
write_tsv(bind_rows(interactions), "interactions")

# 11g.3  Keep the values of every point and annotation
criteria <- c("q_only","q_and_1.5_fold","test_1.5_fold")
labels <- c("q < .05","q < .05 and estimate > 1.5-fold","Test against 1.5-fold")
cohort_names <- c("P11–12, 5 per group","Adult, 5 per group","Adult, 7 per group")
colours <- c("#1A6697","#735098","#BD542E")
points <- calls %>% filter(model == "adjusted") %>%
  group_by(scope,criterion) %>%
  mutate(cohort = case_when(id == "early" ~ 1L, id == "adult" ~ 3L, TRUE ~ 2L),
         y = 4 - match(criterion,criteria) +
           case_when(id == "early" ~ .21, id == "adult" ~ -.21, TRUE ~ .12 * sin((row_number()-3) * 5.1))) %>%
  ungroup()
text_data <- points %>% group_by(scope,criterion,cohort) %>%
  summarise(x = max(n) + ifelse(first(cohort) == 2L,50,43),
            label = median(n), y = 4 - match(first(criterion),criteria) + .21 * (2 - first(cohort)),
            .groups = "drop")
write_tsv(points,"age_figure_counts")
write_tsv(text_data,"age_figure_labels")
count_plot <- ggplot(points, aes(n, y, colour = factor(cohort, levels = 1:3))) +
  geom_point(data = filter(points, cohort == 2L), size = 1.8, alpha = .65) +
  geom_point(data = filter(points, cohort != 2L), size = 2.8) +
  geom_text(data = text_data, aes(x, y, label = label), hjust = 0, size = 3.5, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = setNames(colours, as.character(1:3)), limits = as.character(1:3),
                      labels = cohort_names, name = NULL) +
  scale_y_continuous(breaks = 3:1, labels = labels, limits = c(.55,3.45)) +
  scale_x_continuous(breaks = seq(0,1600,400), limits = c(0,1840)) +
  facet_wrap(~factor(scope,levels = c("standard","common"),
                     labels = c("A     All modeled genes","B     Same genes at both ages"))) +
  labs(x = "Genes meeting each rule", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", strip.text = element_text(face = "bold"), panel.grid.major.y = element_blank())

# Each diamond averages products for distinct pairs of strata. An interval
# describes sensitivity to chromosome omission at fixed sample membership.
stage_pairs <- products %>% filter(scale == "raw", same_stage, source %in% c("DESeq","workbook")) %>%
  mutate(age = ifelse(grepl("^P1[12]_",left), "P11–12","Adult"),
         center = ifelse(source == "DESeq",2,1) + ifelse(age == "P11–12", .163, -.163)) %>%
  group_by(source,age) %>% mutate(y = center + .086 + seq(-.043,.043,length.out = n())) %>% ungroup()
means <- estimates %>%
  filter(panel == "genes50", scale == "raw", source %in% c("DESeq","workbook"),
         metric %in% c("p12_cross","adult_cross")) %>%
  mutate(age = ifelse(metric == "p12_cross","P11–12","Adult"),
         center = ifelse(source == "DESeq",2,1) + ifelse(age == "P11–12",.163,-.163))
write_tsv(stage_pairs,"age_figure_group_pairs")
write_tsv(means,"age_figure_intervals")
n_genes <- means$n[match(c("workbook","DESeq"),means$source)]
pair_plot <- ggplot(stage_pairs, aes(product,y,colour = age)) +
  geom_vline(xintercept = 0, colour = "grey65", linetype = "dotted") +
  geom_point(size = 2.2, alpha = .65) +
  geom_segment(data = means, aes(x = genome_lo,xend = genome_hi,y = center,yend = center), linewidth = .95) +
  geom_point(data = means, aes(x = mean,y = center),shape = 18, size = 3.9) +
  scale_colour_manual(values = c("P11–12" = colours[1],"Adult" = colours[3]), guide = "none") +
  scale_y_continuous(breaks = 1:2, labels = paste(c("Workbook","Salmon"), n_genes,"genes"),
                     limits = c(.58,2.42)) +
  labs(title = "C     Agreement between distinct age, sex and collection groups",
       x = "Mean product of two mutant minus control changes (squared log2 units)",y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold",size = 11))
age_figure <- (count_plot / pair_plot) +
  plot_layout(heights = c(1.4,1)) +
  plot_annotation(title = "How do RNA changes compare across ages?",
    subtitle = "Age and sex adjusted. Purple dots show 21 overlapping adult subsets. Labels give the median for these subsets.",
    caption = paste("Diamonds show mean products for distinct pairs of strata. Lines show 95% chromosome omission intervals.",
                    "Three early and five adult strata include both genotypes. The two measurements use the same animals.", sep = "\n"),
    theme = theme(plot.title = element_text(face = "bold",size = 16),
                  plot.caption = element_text(hjust = 0, size = 10)))
ggsave(file.path(fig, "11g_rna_comparison.pdf"), age_figure, width = 11.8, height = 7.6, device = cairo_pdf)
