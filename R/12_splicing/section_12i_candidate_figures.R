# 12_splicing/section_12i_candidate_figures.R
# Are the main RNA estimates consistent across the same-animal measurements?
# Unit    Gene and analysis, each with its own log2 effect and Wald interval
# Input   12h all_candidate_quantifications.tsv and 12d strand-aware counts
# Outputs 12_splicing/tables/{historical_forest,salmon_forest}.tsv and figures/12i_*.pdf
# From research/R in cleave run   Rscript 12_splicing/section_12i_candidate_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2)})
out <- "12_splicing/tables"
fig <- "12_splicing/figures"
dir.create(fig, recursive = TRUE,showWarnings = FALSE)
estimates <- read.delim(file.path(out,"all_candidate_quantifications.tsv"))
body <- read.delim(file.path(out,"adult_targeted_gene_body_counts.tsv"))
genes <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2",
           "Slc23a1","Slc23a2","Slc2a1","Slc2a3")
reference <- c("adult_workbook","adult_te","adult_te_adjusted","early_workbook","early_alternate")
labels <- c("Adult workbook","Adult TE","Adjusted adult TE","Early TAD workbook","Alternate early workbook")
colours <- c("#21618C","#169A84","#6D9D47","#CD654C","#A14C99")

# 12i.1  Keep the historical Slc23a1 comparison visible with its strand caveat
# Missing genes get no point. Rings flag q < .05 in each genome-wide family.
# Use the rounded Wald multiplier from the original historical figure.
historical <- estimates %>% filter(source %in% reference, gene_symbol %in% genes) %>%
  mutate(label = factor(source, levels = reference,labels = labels),
         y = match(gene_symbol,genes) + (match(source,reference)-3)*.13,
         low = log2FoldChange - 1.95996398454 * lfcSE,
         high = log2FoldChange + 1.95996398454 * lfcSE,
         ring = is.finite(padj) & padj < .05, show = is.finite(log2FoldChange))
print(filter(historical,!show) %>% select(gene_symbol,source))
readr::write_tsv(historical,file.path(out,"historical_forest.tsv"),num_threads = 1)
historical_plot <- ggplot(filter(historical,show),aes(log2FoldChange,y,colour = label)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = low,xmax = high),orientation = "y",width = .07) +
  geom_point(size = 1.7) +
  geom_point(data = filter(historical,show,ring),shape = 1,size = 3.1,show.legend = FALSE) +
  scale_y_reverse(breaks = seq_along(genes),labels = genes) +
  scale_colour_manual(values = setNames(colours,labels)) +
  labs(title = "RNA at methylation-related genes across the historical releases",
       x = "log2(mutant / control) with 95% Wald interval",y = NULL,colour = NULL,
       subtitle = "Rings mark BH q < .05. An absent workbook gene has no point.",
       caption = "Most adult Slc23a1 signal is antisense. See the strand-specific counts in 12d.") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom",panel.grid.major.y = element_blank()) +
  guides(colour = guide_legend(nrow = 2,byrow = TRUE))
ggsave(file.path(fig,"12i_historical_candidates.pdf"),historical_plot,width = 8.9,height = 6.8,device = cairo_pdf)

# 12i.2  Compare the complete age-specific analyses
# The published figure omits the two earlier incomplete Salmon cohorts once
# all ten early libraries are present. Keep their estimates in 12h. Omit
# Slc23a1 here because the strand-specific assay has negligible sense RNA.
print(body %>% filter(gene_symbol == "Slc23a1") %>%
        summarise(sense = sum(n_fragments_gene_body),antisense = sum(n_antisense_fragments)))
main_genes <- setdiff(genes,c("Slc23a1","Slc2a1"))
early <- c("early_workbook","early_workbook_adjusted","early_salmon_adjusted")
adult <- c("adult_workbook","adult_te_adjusted","adult_salmon_adjusted")
names_by_age <- c("TAD workbook","Adjusted TAD","Adjusted early Salmon",
                  "Adult workbook","Adjusted adult TE","Adjusted adult Salmon")
main <- estimates %>% filter(source %in% c(early,adult),gene_symbol %in% main_genes) %>%
  mutate(age = factor(ifelse(source %in% early,"P11–12, 5 + 5","P50–126, 7 + 7"),
                      levels = c("P11–12, 5 + 5","P50–126, 7 + 7")),
         label = factor(source,levels = c(early,adult),labels = names_by_age),
         y = match(gene_symbol,main_genes) + ((match(source,c(early,adult))-1) %% 3 - 1)*.16,
         ring = is.finite(padj) & padj < .05, show = is.finite(log2FoldChange) & is.finite(lfcSE))
readr::write_tsv(main,file.path(out,"salmon_forest.tsv"),num_threads = 1)
main_plot <- ggplot(filter(main,show),aes(log2FoldChange,y,colour = label)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = ci95_low_log2,xmax = ci95_high_log2),orientation = "y",width = .09) +
  geom_point(size = 1.8) +
  geom_point(data = filter(main,show,ring),shape = 1,size = 3.3,show.legend = FALSE) +
  scale_y_reverse(breaks = seq_along(main_genes),labels = main_genes) +
  scale_colour_manual(values = setNames(rep(c("#CC6D47","#A3669E","#168E73"),2),names_by_age)) +
  facet_wrap(~age,ncol = 2) +
  labs(title = "RNA changes estimated in the complete early and adult cohorts",
       subtitle = "Each panel compares measurements from the same animals. Rings mark BH q < .05.",
       x = "log2(mutant / control) with 95% Wald interval",y = NULL,colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom",panel.grid.major.y = element_blank()) +
  guides(colour = guide_legend(nrow = 3,byrow = FALSE))
ggsave(file.path(fig,"12i_salmon_candidates.pdf"),main_plot,width = 10.8,height = 6.5,device = cairo_pdf)
cat("Saved the historical and full-cohort plots to", fig,"\n")
