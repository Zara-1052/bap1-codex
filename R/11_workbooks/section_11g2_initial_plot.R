# 11_workbooks/section_11g2_initial_plot.R
# Did the earlier panel C display the same pairs and intervals?
# Unit    A pair of distinct age, sex and collection strata
# Inputs  11g plotted pair and interval tables
# Outputs 11_workbooks/figures/11g2_panel_versions.pdf and tables/panel_versions_*.tsv
# From research/R in cleave run   Rscript 11_workbooks/section_11g2_initial_plot.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "11_workbooks/tables"
figure <- "11_workbooks/figures/11g2_panel_versions.pdf"
dots <- read.delim(file.path(out,"age_figure_group_pairs.tsv"))
intervals <- read.delim(file.path(out,"age_figure_intervals.tsv"))

# 11g2.1  Restore the initial offset and range
# Count panels A and B already used the same point positions in 11g.
# The early version of panel C put the stratum points over the interval.
initial <- function(d) {
  d %>% mutate(center = ifelse(source == "DESeq",2,1)+ifelse(age == "Adult",-.145,.145))
}
first <- initial(dots) %>% group_by(source,age) %>%
  mutate(y = center+seq(-.048,.048,length.out = n())) %>% ungroup()
points <- bind_rows(initial = first,final = dots,.id = "version")
summary <- bind_rows(initial = initial(intervals),final = intervals,.id = "version")
print(points %>% group_by(source,age,version) %>%
      summarise(pairs = n(),min = min(product),max = max(product),.groups = "drop"))
stopifnot(all(dots$product > -.01 & dots$product < .107),identical(first$product,dots$product))
readr::write_tsv(points,file.path(out,"panel_versions_points.tsv"),num_threads = 1)
readr::write_tsv(summary,file.path(out,"panel_versions_intervals.tsv"),num_threads = 1)

# 11g2.2  Redraw the two display geometries on their own scales
display <- function(name,limits,title) {
  visible <- points[points$version == name, ]
  estimates <- summary[summary$version == name, ]
  ggplot(visible,aes(product,y,colour = age))+
    geom_vline(xintercept = 0,linetype = 3,colour = "grey50")+geom_point(size = 2.4,alpha = .6)+
    geom_segment(data = estimates,aes(x = genome_lo,xend = genome_hi,y = center,yend = center),linewidth = .9)+
    geom_point(data = estimates,aes(x = mean,y = center),shape = 18,size = 4)+
    scale_colour_manual(values = c("P11–12" = "#1A6697","Adult" = "#BD542E"))+
    scale_y_continuous(breaks = 1:2,labels = c("Workbook (8,768 genes)","Salmon (10,333 genes)"),limits = c(.61,2.39))+
    coord_cartesian(xlim = limits,expand = FALSE)+labs(title = title,x = "Mean product (squared log2 units)",y = NULL)+
    theme_minimal(base_size = 11)+theme(panel.grid.major.y = element_blank(),panel.grid.minor = element_blank(),
       legend.title = element_blank(),plot.title = element_text(face = "bold",size = 11))
}
a <- display("initial",c(-.02,.16),"A    Earlier spacing")
b <- display("final",c(-.01,.107),"B    Revised spacing")
combined <- (a/b)+plot_layout(guides = "collect")+
  plot_annotation(title = "Agreement between groups at each age",
  subtitle = "Both versions use the same measurements. Diamonds mark means with chromosome-omission intervals.",
  theme = theme(plot.title = element_text(face = "bold"))) & theme(legend.position = "bottom")
ggsave(figure,combined,width = 10.5,height = 6.6,device = cairo_pdf)
cat("Saved both display versions to",figure,"\n")
