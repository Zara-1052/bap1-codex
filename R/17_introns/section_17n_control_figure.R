# 17_introns/section_17n_control_figure.R
# What do the shared and distinct FANS controls contribute to the position score?
# Unit    One physical FANS library or one difference in log2 units
# Inputs  17j per-library ratios and treatment decomposition
# Outputs 17_introns/figures/17n_controls.pdf and tables/plot_17n_*
# From research/R in cleave run   Rscript 17_introns/section_17n_control_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
inputs <- "16_external_rna/stages/fans_confirmed"
out <- "17_introns/tables"
fig <- "17_introns/figures"
dir.create(fig,showWarnings = FALSE,recursive = TRUE)
read_metric <- function(label) {
  read.delim(file.path(inputs,paste0("gradient_control_",label,".tsv"))) %>%
    filter(variant == "sense",population == "external_parent_main")
}
groups <- c("shared_control","Etv_control_only","Top_control_only","Etv1_KD","Top1_2b_KD")
labels <- c("Shared\nctrl 1, 2","Etv1 only\nctrl 3–6","Top only\nctrl 7–10","Etv1\nKD","Top1/2b\nKD")
colors <- setNames(c("#626A70","#638FB5","#8A9C6F","#285B85","#507642"),groups)
terms <- c("Etv1_response","Top1_2b_response","KD_Etv_minus_Top","control_Etv_minus_Top","difference_in_response")
contrast_labels <- c("Etv1 KD − control","Top1/2b KD − control","Etv1 KD − Top1/2b KD",
                     "Etv1 controls − Top1/2b controls","Difference in responses")
style <- theme_minimal(base_size = 11)+theme(panel.grid.minor = element_blank(),
         plot.title = element_text(face = "bold",size = 12),legend.position = "none")

# 17n.1  Plot the two reused controls only once
points <- read_metric("library_scores") %>% filter(group %in% groups) %>%
  group_by(group) %>% arrange(ratio_score,.by_group = TRUE) %>%
  mutate(center = match(group,groups),x = center+seq(-.10,.10,length.out = n()),average = mean(ratio_score)) %>%
  ungroup()
means <- distinct(points,group,center,average)
readr::write_tsv(points,file.path(out,"plot_17n_points.tsv"))
a <- ggplot(points,aes(x,ratio_score,colour = group))+
  geom_point(size = 2.6,alpha = .9)+
  geom_segment(data = means,aes(x = center-.19,xend = center+.19,y = average,yend = average),linewidth = .85)+
  scale_colour_manual(values = colors)+scale_x_continuous(breaks = 1:5,labels = labels,limits = c(.5,5.5))+
  labs(title = "A    Individual FANS libraries",x = NULL,y = "Mean distal / proximal RNA (log2)")+
  style+theme(panel.grid.major.x = element_blank())

# 17n.2  Subtract the control difference from the knockdown difference
estimates <- read_metric("decomposition") %>% mutate(y = 6-match(contrast,terms))
stopifnot(!anyNA(estimates$y),nrow(points) == 22L)
readr::write_tsv(estimates,file.path(out,"plot_17n_estimates.tsv"))
b <- ggplot(estimates,aes(effect,y))+
  geom_vline(xintercept = 0,linetype = 2,colour = "grey60")+
  geom_errorbar(aes(xmin = ci_low,xmax = ci_high),orientation = "y",width = .14,colour = "#254459")+
  geom_point(size = 2.4,colour = "#254459")+
  scale_y_continuous(breaks = 5:1,labels = contrast_labels,limits = c(.5,5.5))+
  labs(title = "B    Decomposing the difference",x = "Position score contrast (log2)",y = NULL)+
  style+theme(panel.grid.major.y = element_blank())
figure <- (a | b)+plot_layout(widths = c(1.3,1))+
  plot_annotation(title = "Control groups differ in their intronic RNA position scores",
     subtitle = "Shared controls cancel in the direct comparison. Intervals use independent contributing groups and Welch degrees of freedom.",
     caption = "KD denotes knockdown. Each score averages 1,322 commonly measured genes.")
ggsave(file.path(fig,"17n_controls.pdf"),figure,width = 11.8,height = 4.8,device = cairo_pdf)
cat("Saved",nrow(points),"library measurements and the figure under",fig,"\n")
