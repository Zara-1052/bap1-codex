# 16_external_rna/section_16x_pooled_figures.R
# What do the pooled RNA comparisons say about position and relative agreement?
# Unit    One long gene in a cumulative curve, then a fitted comparison
# Inputs  16t,t2 and 16u saved pooled RNA tables
# Outputs 16_external_rna/figures/16x_{position,pooled}.pdf and tables/plot_16x_*
# From research/R in cleave run   Rscript 16_external_rna/section_16x_pooled_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
tables <- "16_external_rna/tables"
figures <- "16_external_rna/figures"
dir.create(figures,showWarnings = FALSE,recursive = TRUE)
read_input <- function(name) data.table::fread(file.path(tables,paste0("coverage_",name)),
                                               data.table = FALSE,nThread = 1)
save_data <- function(x,label) readr::write_tsv(x,file.path(tables,paste0("plot_16x_",label,".tsv")))
style <- theme_minimal(base_size = 11)+theme(panel.grid.minor = element_blank(),panel.grid.major.y = element_blank(),
     plot.title = element_text(face = "bold",size = 12),legend.position = "bottom",
     plot.margin = margin(7,14,7,8))
colors <- c(Etv1 = "#336C94",Top = "#447344",Bap1 = "#B15B18")

# 16x.1  Compare distal and proximal changes on the same long genes
# Each observation contributes exactly one step of 1/n. Count all estimates
# outside the plotted quantile limits and retain them in the saved table.
d <- read_input("common_fans_effects.tsv.gz")
ends <- c("etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic","top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic")
long <- d %>% filter(biotype == "protein_coding",length >= 100000L,if_all(all_of(ends),~.x >= 1),
                     is.finite(etv1_intronic_gradient_pc0),is.finite(top1_2b_intronic_gradient_pc0))
curves <- long %>% select(gid,Etv1 = etv1_intronic_gradient_pc0,Top = top1_2b_intronic_gradient_pc0) %>%
  tidyr::pivot_longer(-gid,names_to = "panel",values_to = "gradient") %>%
  arrange(panel,gradient) %>% group_by(panel) %>% mutate(cdf = row_number()/n(),mean = mean(gradient)) %>% ungroup()
bounds <- curves %>% group_by(panel) %>% summarise(low = quantile(gradient,.005),high = quantile(gradient,.995),
           average = first(mean),.groups = "drop")
limits <- c(min(-.7,bounds$low),max(.7,bounds$high))
curves$visible <- between(curves$gradient,limits[1],limits[2])
save_data(curves,"curves")
save_data(bounds,"curve_limits")
legend <- setNames(sprintf("%s (mean %+.3f)",c("Etv1","Top1/2b"),bounds$average),bounds$panel)
a <- ggplot(curves,aes(gradient,cdf,colour = panel))+
  geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+geom_step(direction = "hv",linewidth = .9)+
  coord_cartesian(xlim = limits,ylim = c(0,1.02),expand = FALSE)+
  scale_colour_manual(values = colors,labels = legend,name = NULL)+
  labs(title = sprintf("A    Shared long genes (n = %s)",format(nrow(long),big.mark = ",")),
       subtitle = sprintf("%d estimates outside the displayed range",sum(!curves$visible)),
       x = "Intronic 3′ minus 5′ change (log2)",y = "Cumulative fraction of genes")+style+
  theme(panel.grid.major.y = element_line(colour = "grey91",linewidth = .3))

# 16x.2  Display library uncertainty only where biological replicates exist
matched <- function(name) filter(read_input(name),stage == "adult",matching == "expression_and_state",
                               long_min == 100000L,!exclude_overlaps)
effects <- matched("length_matched_contrasts.tsv")
lab <- matched("length_matched_bap1_library_models.tsv")
stopifnot(nrow(effects) == 1,nrow(lab) == 1)
values <- data.frame(label = c("Adult Bap1 exons","Etv1 exons","Etv1 introns","Top1/2b exons","Top1/2b introns"),
  panel = c("Bap1","Etv1","Etv1","Top","Top"),y = 5:1,
  estimate = c(lab$mut_minus_ctrl,effects$etv1_lfc_exon_union_pc1_median_centered,
        effects$etv1_lfc_intron_only_pc1_median_centered,effects$top1_2b_lfc_exon_union_pc1_median_centered,
        effects$top1_2b_lfc_intron_only_pc1_median_centered),
  low = c(lab$ci_low,rep(NA_real_,4)),high = c(lab$ci_high,rep(NA_real_,4)))
save_data(values,"length")
b <- ggplot(values,aes(estimate,y,colour = panel))+
  geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+
  geom_errorbar(data = filter(values,is.finite(low)),aes(xmin = low,xmax = high),width = .14,orientation = "y")+
  geom_point(size = 2.7)+scale_y_continuous(breaks = values$y,labels = values$label,limits = c(.5,5.5))+
  scale_colour_manual(values = colors,guide = "none")+
  labs(title = "B    Balanced expression and state",subtitle = "Only the Bap1 estimate has a 95% library interval.",
       x = "Long minus short RNA response (log2)",y = NULL)+style
position <- (a | b)+plot_layout(widths = c(1.12,1))+
  plot_annotation(title = "Position and length in pooled FANS RNA",
                  caption = "Long genes span at least 100 kb. The short group spans less than 25 kb.")
ggsave(file.path(figures,"16x_position.pdf"),position,width = 11,height = 4.9,device = cairo_pdf)

# 16x.3  Compare three assays after accounting for pooled development
# The adult measurements reuse animals. Pair each gene-level association
# with a Bap1 sample score from the same external response.
signals <- read_input("cross_assay_bap1_correlations.tsv")
scores <- read_input("cross_assay_bap1_library_signatures.tsv")
panels <- c("brd4_exon","etv1_exon","top1_2b_exon","brd4_exon_minus_etv1_exon")
names <- c("Brd4 (TRAP)","Etv1 (FANS)","Top1/2b (FANS)","Brd4 minus Etv1")
ages <- c("adult","adult_salmon","p12")
age_labels <- c("Adult exon counts","Adult Salmon","P11–12 Salmon")
palette <- setNames(c("#254F7B","#629CBD","#B05A25"),ages)
model <- "partial_plus_trap_development"
points <- signals %>% filter(min_signal == 1,!exclude_overlaps,!long_only,
   .data$model == .env$model,panel %in% panels[1:3]) %>% mutate(y = 4-match(panel,panels)+.22*(2-match(stage,ages)))
intervals <- scores %>% filter(.data$model == .env$model,panel %in% panels) %>%
   mutate(y = 5-match(panel,panels)+.22*(2-match(stage,ages)))
save_data(points,"pooled_associations")
save_data(intervals,"pooled_scores")
age_scale <- scale_colour_manual(values = palette,breaks = ages,labels = age_labels,name = NULL)
a <- ggplot(points,aes(pearson,y,colour = stage))+
  geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+geom_point(size = 2.6)+age_scale+
  scale_y_continuous(breaks = 3:1,labels = names[1:3],limits = c(.5,3.5))+
  labs(title = "A    Pooled external RNA on common genes",x = "Partial Pearson r with Bap1 RNA",y = NULL)+style
b <- ggplot(intervals,aes(mut_minus_ctrl,y,colour = stage))+
  geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+
  geom_errorbar(aes(xmin = ci_low,xmax = ci_high),width = .12,orientation = "y")+
  geom_point(size = 2.4)+age_scale+guides(colour = "none")+
  scale_y_continuous(breaks = 4:1,labels = names,limits = c(.5,4.5))+
  labs(title = "B    Bap1 library scores",x = "Mutant minus control score (log2)",y = NULL)+style
pooled <- ((a | b)+plot_layout(guides = "collect")+
  plot_annotation(title = "Associations after adjustment for normal granule-cell RNA",
      caption = "Intervals show biological-library uncertainty in Bap1 scores. The two adult measurements use the same animals.")) &
  theme(legend.position = "bottom")
ggsave(file.path(figures,"16x_pooled.pdf"),pooled,width = 11,height = 5.1,device = cairo_pdf)
cat("Saved pooled comparisons under",figures,"\n")
