# 13_cell_state/section_13e_state_figures.R
# Are marker changes broad, and do adult RNA changes oppose maturation?
# Unit    Panel coefficient or control partition, with source-specific genes
# Inputs  13a targeted scores, 13b independent scores and 13d original label fits
# Outputs 13_cell_state/figures/*.pdf and tables/plot_*.tsv
# From research/R in mariner_env run   Rscript 13_cell_state/section_13e_state_figures.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("shared/formats.R")
out <- "13_cell_state/tables"
fig <- "13_cell_state/figures"
dir.create(fig,recursive = TRUE,showWarnings = FALSE)
write_plot_table <- function(d,name) {
  readr::write_tsv(d,file.path(out,paste0("plot_",name,".tsv")),num_threads = 1)
  cat(name,nrow(d),"plot rows\n")
}

# 13e.1  Show the exact historical marker panel model choices
# The original panel contrasts used unadjusted early workbook fits. Adjusted
# early and all seven measurement variants remain in the underlying table.
targeted <- read.delim(file.path(out,"cell_marker_panel_sensitivity.tsv"))
panels <- c("granule_mature","granule_lineage","granule_progenitor","cycling","purkinje",
            "inhibitory","interneuron","astrocyte","bergmann","oligodendrocyte","opc",
            "microglia","vascular","non_target_broad","non_target_minus_granule_lineage",
            "non_target_minus_granule_mature","ubc")
display <- c("Mature granule","Granule lineage","Granule progenitor","Cycling","Purkinje",
             "Inhibitory","Interneuron","Astrocyte","Bergmann glia","Oligodendrocyte","OPC",
             "Microglia","Vascular","Broad non-target","Non-target minus lineage",
             "Non-target minus mature","UBC (Eomes alone)")
sources <- c("adult_te","adult","p12_tads","p12_early_modality")
labels <- c("Adult TE adjusted","Adult workbook adjusted","Early TAD","Early alternate")
marker_points <- targeted %>% filter(panel_or_gene %in% panels,
    (source %in% sources[1:2] & model == "metadata_adjusted") |
    (source %in% sources[3:4] & model == "unadjusted")) %>%
  mutate(y = match(panel_or_gene,panels) + (match(source,sources)-2.5)*.15,
         measurement = factor(source,levels = sources,labels = labels),ring = padj_panels < .05)
write_plot_table(marker_points,"targeted")
marker_plot <- ggplot(marker_points,aes(log2_effect,y,colour = measurement)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = ci95_low,xmax = ci95_high),orientation = "y",width = .07) +
  geom_point(size = 1.8) +
  geom_point(data = filter(marker_points,ring),shape = 1,size = 3.4,show.legend = FALSE) +
  scale_y_reverse(breaks = seq_along(panels),labels = display) +
  scale_colour_manual(values = setNames(c("#078C74","#23659A","#C9674F","#9758A6"),labels)) +
  labs(title = "Cell identity and maturation markers in nuclear RNA",
       subtitle = "Rings mark BH q < .05 among tested panels within each analysis.",
       x = "Mutant minus control marker score (log2 units, 95% interval)",y = NULL,colour = NULL,
       caption = "Marker abundance can reflect both cell state and the composition of a sample.") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom",panel.grid.major.y = element_blank())
ggsave(file.path(fig,"13e_targeted.pdf"),marker_plot,width = 9.7,height = 7.5,device = cairo_pdf)

# 13e.2  Compare top-100 signatures from the independently ranked cells
# The early group uses two measurements and the adult group uses three.
# All estimates in this display use the metadata-adjusted model.
reference <- read.delim(file.path(out,"xu_reference_signature_effects.tsv"))
classes <- c("Granule","Purkinje","Basket","Astrocyte","Oligo","OPC")
early <- c("p12_tads","salmon_p12")
adult <- c("adult","adult_te","salmon_adult")
class_points <- reference %>% filter(model == "adjusted",top_n == 100,source %in% c(early,adult)) %>%
  mutate(age = factor(ifelse(source %in% early,"P11–12","Adult"),levels = c("P11–12","Adult")),
         measurement = case_when(source == "adult_te" ~ "TE counts",
                                 startsWith(source,"salmon") ~ "Salmon",TRUE ~ "Workbook"),
         offset = ifelse(source %in% early, match(source,early)-1.5, match(source,adult)-2),
         y = match(cell_class,classes) + .22 * offset, ring = padj_classes < .05)
write_plot_table(class_points,"sorted_nuclei")
ref_plot <- ggplot(class_points,aes(log2_effect,y,colour = measurement)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = ci95_low,xmax = ci95_high),orientation = "y",width = .09) +
  geom_point(size = 2.1) +
  geom_point(data = filter(class_points,ring),shape = 1,size = 3.8,show.legend = FALSE) +
  scale_y_reverse(breaks = seq_along(classes),labels = classes) +
  scale_colour_manual(values = c(Workbook = "#CC6D47","TE counts" = "#9563A9", Salmon = "#168E73")) +
  facet_wrap(~age) +
  labs(title = "Top 100 markers per class from independently sorted adult nuclei",
       subtitle = "Adjusted for metadata. Rings mark BH q < .05 across six classes.",
       x = "Mutant minus control mean score (log2 units, 95% interval)",y = NULL,colour = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom",panel.grid.major.y = element_blank())
ggsave(file.path(fig,"13e_reference.pdf"),ref_plot,width = 9.6,height = 4.8,device = cairo_pdf)

# 13e.3  Recreate the original development figure using its initial ID map
# Changing to the updated-symbol table provides the second calculation.
# The crosses reuse controls, while points divide the seven controls into
# groups of three and four. Jitter on the x axis is for visibility only.
stats <- read.delim(file.path(out,"rna_developmental_alignment_crossfit.tsv")) %>%
  filter(min_control_mean == 50)
sources <- c("p12_tads","p12_early_modality","salmon_all")
names_source <- c("TAD","Alternate","Salmon")
np <- reticulate::import("numpy",convert = FALSE)
stream <- np$random$default_rng(15L)
points <- summaries <- fractions <- list()
for (i in seq_along(sources)) {
  distinct <- filter(stats,source == sources[i],split != "shared_all_controls")
  shared <- filter(stats,source == sources[i],split == "shared_all_controls")
  stopifnot(nrow(distinct) == 35L,nrow(shared) == 1L)
  for (method in c("pearson","spearman")) {
    x <- as.numeric(method == "spearman") + (i-2)*.22
    jitter <- as.numeric(reticulate::py_to_r(stream$uniform(-.065,.065,35L)))
    points[[length(points)+1L]] <- data.frame(source = names_source[i],method,split = distinct$split,
                                             x = x + jitter, r = distinct[[method]])
    summaries[[length(summaries)+1L]] <- data.frame(source = names_source[i],method,x,
            median = median(distinct[[method]]),shared = shared[[method]])
  }
  for (direction in c("up","down")) {
    prefix <- paste0("genotype_",direction,"_")
    opposite <- mean(distinct[[paste0(prefix,"strong_opposite_development_fraction")]])
    concordant <- mean(distinct[[paste0(prefix,"strong_concordant_development_fraction")]])
    n <- median(distinct[[paste0(prefix,"n")]])
    fractions[[length(fractions)+1L]] <- data.frame(source = names_source[i],direction,n,
      label = sprintf("%s %s (n = %d)",names_source[i],direction,n),
      category = c("Opposite","Concordant","Small"),fraction = c(opposite,concordant,1-opposite-concordant))
  }
}
points <- bind_rows(points)
summaries <- bind_rows(summaries)
fractions <- bind_rows(fractions)
fractions$label <- factor(fractions$label,rev(unique(fractions$label)))
fractions$category <- factor(fractions$category,levels = c("Opposite","Concordant","Small"))
write_plot_table(points,"control_splits")
write_plot_table(summaries,"control_medians")
write_plot_table(fractions,"development_direction")
correlations <- ggplot(points,aes(x,r,colour = source)) +
  geom_hline(yintercept = 0,colour = "grey60") + geom_point(alpha = .55,size = 1.6) +
  geom_segment(data = summaries,aes(x = x-.08,xend = x+.08,y = median,yend = median),linewidth = .9) +
  geom_point(data = summaries,aes(y = shared),shape = 4,size = 3,stroke = 1,colour = "black") +
  scale_x_continuous(breaks = 0:1,labels = c("Pearson","Spearman")) +
  scale_colour_manual(values = setNames(c("#246D8E","#956BB3","#158D71"),names_source)) +
  labs(title = "Disjoint controls, 35 splits",x = NULL,y = "Correlation across genes",colour = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
directions <- ggplot(fractions,aes(fraction,label,fill = category)) +
  geom_col(position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c(Opposite = "#E29B44",Concordant = "#3386B1",Small = "#E4E7E9")) +
  labs(title = "Genotype effects of at least 0.5 log2 units",
       x = "Mean fraction across splits",y = NULL,fill = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
development <- (correlations | directions) + plot_layout(widths = c(1,1.35)) +
  plot_annotation(title = "Only weak genome-wide opposition to maturation in adult mutants",
    subtitle = "Crosses reuse adult controls. Bars classify the normal age change. Counts are median numbers of genes per split.",
    theme = theme(plot.title = element_text(size = 15,face = "bold")))
ggsave(file.path(fig,"13e_development.pdf"),development,width = 11.6,height = 5,device = cairo_pdf)
cat("Saved three figures to",fig,"\n")
