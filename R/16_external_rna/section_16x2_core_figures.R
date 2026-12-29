# 16_external_rna/section_16x2_core_figures.R
# How much stronger is the Brd4 association in counted RNA?
# Unit    A common-gene correlation, conditional score difference or individual library
# Inputs  16q adjusted models, 16r depth replicates and 16s individual scores
# Outputs 16_external_rna/figures/16x2_{core,libraries}.pdf and tables/plot_16x2_*
# From research/R in cleave run   Rscript 16_external_rna/section_16x2_core_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "16_external_rna/tables"
stage_dir <- "16_external_rna/stages/TRAP_KD"
fig <- "16_external_rna/figures"
dir.create(fig,showWarnings = FALSE,recursive = TRUE)
read_model <- function(name) read.delim(file.path(stage_dir,paste0(name,".tsv")),quote = "")
save <- function(x,label) readr::write_tsv(x,file.path(out,paste0("plot_16x2_",label,".tsv")),na = "")
ages <- c("adult","adult_salmon","p12")
age_labels <- c("Adult exons","Adult Salmon","P11–12 Salmon")
age_colors <- c("#2F6084","#7AABC9","#AD572E")
panels <- c("brd4","etv1","top1_2b")
panel_labels <- c("Brd4","Etv1","Top1/2b")
selected_model <- "plus_pooled_normal_TRAP"
style <- theme_minimal(base_size = 11)+theme(axis.title.y = element_blank(),panel.grid.minor = element_blank(),
  panel.grid.major.y = element_blank(),plot.title = element_text(face = "bold",size = 11),
  legend.position = "bottom",legend.title = element_blank(),legend.text = element_text(size = 9))

# 16x2.1  Align all direct comparisons to Brd4 minus Etv1
# The fitted tables contain the opposite contrast. Negating its effect
# also exchanges the lower and upper endpoints. Use the depth range only
# as a sensitivity band. All 100 iterations reuse physical libraries.
associations <- read_model("core_pooled_normal_correlations") %>% filter(model == selected_model)
points <- associations %>% filter(population == "all",panel %in% panels) %>%
  transmute(stage,panel,y = 4-match(panel,panels)+.22*(2-match(stage,ages)),x = pearson,low = lo,high = hi,group = stage)
contrasts <- associations %>% filter(panel == "etv1_minus_brd4",population %in% c("all","outside_selected")) %>%
  transmute(stage,group = population,y = 4-match(stage,ages)+.22*(population == "all"),x = -pearson,low = -hi,high = -lo)
depth <- read_model("full_exon_equal_depth_sensitivity") %>% group_by(stage) %>%
  summarise(group = "depth",y = 4-match(first(stage),ages)-.22,x = median(brd4_minus_etv1),
            low = min(brd4_minus_etv1),high = max(brd4_minus_etv1),.groups = "drop")
contrasts <- bind_rows(contrasts,depth)
lab <- read_model("core_pooled_normal_bap1_library") %>%
  filter(population == "all",model == selected_model,panel == "etv1_minus_brd4") %>%
  transmute(stage,group = "lab",y = 4-match(stage,ages)+.14,x = -mut_minus_ctrl,low = -ci_high,high = -ci_low)
external <- read_model("core_pooled_normal_external_direct") %>%
  filter(population == "all",model == selected_model,panel == "etv1_minus_brd4",normalization == "common_library_CPM") %>%
  transmute(stage,group = "external",y = 4-match(stage,ages)-.14,x = -effect,low = -ci_high,high = -ci_low)
scores <- bind_rows(lab,external)
save(points,"correlations")
save(contrasts,"contrasts")
save(scores,"scores")
interval_panel <- function(data,labels,palette,legend,title,axis) {
  stopifnot(all(data$low <= data$x & data$x <= data$high))
  ggplot(data,aes(x,y,colour = group))+
    geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+
    geom_errorbar(aes(xmin = low,xmax = high),width = .12,orientation = "y")+
    geom_point(size = 2.3)+
    scale_y_continuous(breaks = 3:1,labels = labels,limits = c(.4,3.6))+
    scale_colour_manual(values = palette,breaks = names(palette),labels = legend)+
    guides(colour = guide_legend(ncol = 1,byrow = TRUE))+
    labs(title = title,x = axis,y = NULL)+style
}
a <- interval_panel(points,panel_labels,setNames(age_colors,ages),age_labels,
                    "A    Count-based associations","Partial Pearson r with Bap1 RNA")
b <- interval_panel(contrasts,age_labels,c(all = "#9B4D33",outside_selected = "#477362",depth = "#646464"),
    c("All common genes","Outside published panels","Equal depth, 6 + 6 (range)"),"B    Brd4 minus Etv1","Difference in correlation")
c <- interval_panel(scores,age_labels,c(lab = "#AB562E",external = "#326884"),
    c("Bap1 libraries","External libraries"),"C    Brd4 minus Etv1 score","Difference in log2 response")
figure <- (a | b | c)+plot_annotation(title = "The Brd4 association survives equal-depth sampling",
    caption = "A and B resample 5 Mb blocks except for the gray ranges. C uses biological libraries. Adult measurements reuse the same animals.")
ggsave(file.path(fig,"16x2_core.pdf"),figure,width = 13.4,height = 5.4,device = cairo_pdf)

# 16x2.2  Show each library once in its contrast
# External observations have Bap1-derived weights. The lower panel reverses
# the scoring direction. Center within age and comparison using controls.
individual <- read_model("core_library_scores") %>% filter(stage %in% c("adult","p12"))
public <- individual %>% filter(study == "external") %>% group_by(stage,panel) %>%
  mutate(relative = score-mean(score[condition == "control"])) %>%
  group_by(stage,panel,condition) %>% arrange(relative,.by_group = TRUE) %>%
  mutate(center = match(panel,panels)+ifelse(condition == "control",-.15,.15),
         x = center+seq(-.07,.07,length.out = n())) %>% ungroup()
laboratory <- individual %>% filter(study == "Bap1") %>% select(stage,sample,condition,panel,score) %>%
  tidyr::pivot_wider(names_from = panel,values_from = score) %>% group_by(stage) %>%
  mutate(difference = brd4-etv1,relative = difference-mean(difference[condition == "control"])) %>%
  group_by(stage,condition) %>% arrange(relative,.by_group = TRUE) %>%
  mutate(center = ifelse(condition == "control",1,2),x = center+seq(-.1,.1,length.out = n())) %>% ungroup()
save(public,"public_libraries")
save(laboratory,"lab_libraries")
library_panel <- function(points,labels,title,axis,width) {
  means <- points %>% group_by(stage,condition,center) %>% summarise(y = mean(relative),.groups = "drop")
  ggplot(points,aes(x,relative,colour = condition))+
    geom_hline(yintercept = 0,colour = "grey65",linetype = 2)+geom_point(size = 2.5,alpha = .88)+
    geom_segment(data = means,aes(x = center-width,xend = center+width,y = y,yend = y),linewidth = .9)+
    facet_wrap(~stage,nrow = 1,labeller = as_labeller(c(adult = "Adult",p12 = "P11–12")))+
    scale_colour_manual(values = c(control = "#467D9D",perturbed = "#BB593D"),labels = c("Control","Perturbed"))+
    scale_x_continuous(breaks = seq_along(labels),labels = labels,limits = c(.6,length(labels)+.4))+
    labs(title = title,y = axis,x = NULL,colour = NULL)+theme_minimal(base_size = 11)+
    theme(panel.grid.major.x = element_blank(),panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"),strip.text = element_text(face = "bold"))
}
a <- library_panel(public,panel_labels,"A    External samples scored with Bap1 weights","Relative score (log2)",.09)
b <- library_panel(laboratory,c("Control","Bap1 mutant"),"B    Bap1 RNA scored with Brd4 minus Etv1 weights",
                   "Relative score (log2)",.16)
plot <- ((a / b)+plot_layout(guides = "collect")+
   plot_annotation(caption = "Each score is centered on its control mean. Colored lines show group means.")) &
   theme(legend.position = "bottom")
ggsave(file.path(fig,"16x2_libraries.pdf"),plot,width = 10,height = 7.2,device = cairo_pdf)
cat("Saved the response and individual-library figures in",fig,"\n")
