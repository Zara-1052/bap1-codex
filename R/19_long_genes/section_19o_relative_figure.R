# 19_long_genes/section_19o_relative_figure.R
# How does RNA amount differ from position and the intron-to-junction ratio?
# Unit    A long-gene group, a chromosome omission estimate or an RNA library
# Inputs  17g adult gradients, 19m2 correlations, 19n ratio comparisons, 10a metadata
# Outputs 19_long_genes/figures/19o_relative.pdf and tables/plotted_*.tsv
# From research/R in cleave run   Rscript 19_long_genes/section_19o_relative_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
figure <- "19_long_genes/figures/19o_relative.pdf"
dir.create(dirname(figure),showWarnings = FALSE,recursive = TRUE)
blue <- "#22537D"
orange <- "#B64D27"
teal <- "#007D78"
style <- theme_minimal(base_size = 11)+theme(panel.grid.major.y = element_blank(),panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold",size = 12),legend.position = "bottom",legend.title = element_blank(),
  plot.margin = margin(9,13,8,8))
zero <- geom_vline(xintercept = 0,linetype = 2,colour = "#91A3B0")
save_points <- function(x,label) write_long(x,file.path(out,paste0("plotted_",label,".tsv")))

# 19o.1  Amount and distal / proximal score have the same log2 units
groups <- c("Etv","Brd","all_long")
gradients <- read_long("17_introns/tables/gradient_effects.tsv.gz") %>%
  filter(ends == "main",minimum == 10,variant == "intron_pairs_sense",pseudocount == .5,
         panel %in% groups,metric %in% c("total","ratio")) %>% rename(value = estimate)
save_points(gradients,"gradient")
gradients$y <- match(gradients$panel,groups)+ifelse(gradients$metric == "total",.13,-.13)
a <- ggplot(gradients,aes(value,y,colour = metric))+
  zero+geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .95)+geom_point(size = 2.5)+
  scale_y_continuous(breaks = 1:3,labels = c("Etv1 list (29)","Brd4 list (61)","All (1,508)"),limits = c(.5,3.6))+
  scale_colour_manual(values = c(total = blue,ratio = orange),breaks = c("total","ratio"),
                      labels = c("All intronic","Distal / proximal"))+
  coord_cartesian(xlim = c(-.93,.39))+
  labs(title = "A    Amount and position of intronic RNA",subtitle = "Mutant minus control across seven libraries per group",
       x = "Genotype effect (log2)",y = NULL)+style

# 19o.2  Separate chromosome uncertainty from uncertainty across libraries
methods <- c("scaled_covariance","pearson","rank")
correlations <- read_long(file.path(out,"component_effects.tsv.gz")) %>%
  filter(specification == "main",read_cut == 10,measure == "intron_minus_junction",outcome == "share",
         control %in% c("none","normal"),method %in% methods)
save_points(correlations,"correlations")
correlations$y <- match(correlations$method,methods)+ifelse(correlations$control == "none",.13,-.13)
b <- ggplot(correlations,aes(value,y,colour = control))+
  zero+geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .95)+geom_point(size = 2.5)+
  scale_y_continuous(breaks = 1:3,labels = c("Repeatability adjusted","Pearson","Spearman"),limits = c(.5,3.6))+
  scale_colour_manual(values = c(none = blue,normal = teal),labels = c("Raw (1,219)","Adjusted (1,218)"))+
  coord_cartesian(xlim = c(-.053,.217))+
  labs(title = "B    RNA association with 5hmCG share",subtitle = "Intron minus splice-junction correlation",
       x = "Difference in correlation",y = NULL)+style

# 19o.3  Show each individual library and the age-matched comparison
# Matched numbers denote the age and sex groups. Litter membership is unknown.
relative <- read_long(file.path(out,"relative_effects.tsv.gz"))
samples <- read_long(file.path(out,"relative_libraries.tsv.gz")) %>%
  filter(kind == "main",cut == 10,target == "share",metric == "intron_minus_junction",control == "none")
library_data <- read_long("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage == "adult") %>% arrange(public_name) %>% select(public_name,age_days,sex,condition) %>%
  inner_join(select(samples,sample,score),by = c("public_name" = "sample"),relationship = "one-to-one") %>%
  mutate(pair = as.integer(sub("^.*([0-9])$","\\1",public_name)))
save_points(library_data,"libraries")
lines <- library_data %>% group_by(pair) %>% summarise(ctrl = score[condition == "ctrl"],mut = score[condition == "mut"],
        label = paste0(first(pair),"    P",first(age_days),"   ",toupper(substr(first(sex),1,1))),.groups = "drop")
c <- ggplot(library_data,aes(score,8-pair,colour = condition))+zero+
  geom_segment(data = lines,aes(x = ctrl,xend = mut,y = 8-pair,yend = 8-pair),inherit.aes = FALSE,
               colour = "#9BAEBC",linewidth = .85)+geom_point(size = 2.5)+
  scale_y_continuous(breaks = 7:1,labels = lines$label,limits = c(.4,7.6))+
  scale_colour_manual(values = c(ctrl = blue,mut = orange),labels = c("Control","Mutant"))+
  labs(title = "C    Relative RNA signal by sample",subtitle = "Slope for the log2 intron / junction ratio",
       x = "Log2 ratio per SD of DNA share change",y = NULL)+style

# 19o.4  Compare normal-state, abundance and opposite-batch controls
slopes <- relative %>% filter(target == "share",cut == 10,metric == "intron_minus_junction",
    (kind == "main" & control %in% c("none","external","abundance","B1_hold","B2_hold")) |
      (kind == "common_splice" & control == "abundance")) %>% rename(value = delta)
stopifnot(nrow(slopes) == 6L,nrow(correlations) == 6L,nrow(gradients) == 6L,
          abs(mean(lines$mut-lines$ctrl)-slopes$value[1]) < 1e-9)
save_points(slopes,"slopes")
slopes$y <- 6:1
d <- ggplot(slopes,aes(value,y,colour = control == "none"))+zero+
  geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .95)+geom_point(size = 2.5)+
  scale_y_continuous(breaks = 1:6,labels = c("Shared junctions","DNA batch 2","DNA batch 1","+ RNA levels",
      "Normal profiles","Unadjusted"),limits = c(.4,6.6))+
  scale_colour_manual(values = c("FALSE" = teal,"TRUE" = blue),guide = "none")+
  coord_cartesian(xlim = c(-.021,.101))+
  labs(title = "D    Effect on the relative RNA slope",subtitle = "Mutant minus control across RNA libraries",
       x = "Slope difference (log2 ratio per residual SD)",y = NULL)+style
combined <- ((a | b) / (c | d))+
  plot_annotation(title = "Long genes in adult Bap1 mutant cerebellum",
    subtitle = "Nuclear RNA and gene-body DNA modification. Share is 5hmCG divided by the sum of 5mCG and 5hmCG.",
    caption = paste("B–D exclude genes in the external long-transcript lists. A and D show 95% library intervals. B uses chromosome omission.",
                    "Shared junctions occur in every annotated transcript (333 genes). The comparisons in C are matched by age and sex.",sep = "\n"),
    theme = theme(plot.title = element_text(face = "bold",size = 16),plot.caption = element_text(hjust = 0)))
ggsave(figure,combined,width = 12,height = 8.1,device = cairo_pdf)
cat(nrow(library_data),"RNA libraries, mean matched difference",mean(lines$mut-lines$ctrl),"\nSaved",figure,"\n")
