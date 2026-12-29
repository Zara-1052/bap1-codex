# 18_local_rna/section_18v_summit_figure.R
# Is there a central, outward RNA increase at early-only RING1B gains?
# Unit    A group effect, a summit count or a 250 bp strand profile
# Inputs  18d,e,f2,g profiles, groups, factors, corrected effects and detection
# Outputs 18_local_rna/figures/18v_summit_rna.pdf and tables/{summit_profiles,plot_summit_*}
# From research/R in cleave run   Rscript 18_local_rna/section_18v_summit_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("18_local_rna/summit_groups.R")
out <- "18_local_rna/tables"
figure <- "18_local_rna/figures/18v_summit_rna.pdf"
dir.create(dirname(figure),recursive = TRUE,showWarnings = FALSE)
sites <- readRDS(file.path(out,"summit_sites.rds"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites) %>% filter(early == 1,late == 1)
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
profiles <- readRDS(file.path(out,"profiles.rds"))
fx <- read.delim(file.path(out,"effects_exact.tsv.gz"))
detection <- read.delim(file.path(out,"detection.tsv"))
blue <- "#22537D"
orange <- "#B64D27"
style <- theme_minimal(base_size = 11)+theme(panel.grid.minor = element_blank(),
   plot.title = element_text(face = "bold",size = 12),legend.position = "bottom",legend.title = element_blank(),
   plot.margin = margin(8,12,7,7),legend.text = element_text(size = 9))

# 18v.1  Keep all summits in the per-library depth denominator
# Divide mean aligned bases by the size factor and the 250 bp bin width.
# Preserve both chromatin groups, even though only gain curves are shown.
bases <- profiles$base
libs <- meta[match(dimnames(bases)[[2]],meta$public_name), ]
summaries <- list()
for (group in c("R_below","R_gain")) {
  d <- groups[groups$group == group, ]
  masks <- list(all = rep(TRUE,nrow(d)),distal = d$distal,distal_intergenic = d$distal & d$intergenic_2kb,
                distal_intronic = d$distal & d$intronic_no_exon)
  for (subset in names(masks)) {
    idx <- d$index[masks[[subset]]]
    average <- colMeans(bases[idx,,, ,drop = FALSE])
    depth <- sweep(average,1L,libs$size_factor,"/")/250
    grid <- expand.grid(sample = libs$public_name,strand = c("+","-"),start = profiles$bins[,1],stringsAsFactors = FALSE)
    summaries[[length(summaries)+1L]] <- data.frame(group,subset,n = length(idx),grid,
       condition = libs$condition[match(grid$sample,libs$public_name)],end = grid$start+250L,depth = as.vector(depth))
  }
}
profile <- bind_rows(summaries)
readr::write_tsv(profile,file.path(out,"summit_profiles.tsv.gz"),num_threads = 1)

# 18v.2  Compare local abundance against focal enrichment
sets <- c("all","distal","distal_k4_strict","distal_intergenic_2kb")
labels <- c("All gains","Distal","Distal, strict H3K4me3","Distal, no gene ±2 kb")
effects <- fx %>% filter(early == 1,late == 1,group == "R_gain",normalization == "size_factor",
                 subset %in% sets,metric %in% c("total_core_logmean","focal_log")) %>%
  mutate(y = 5-match(subset,sets)+ifelse(metric == "total_core_logmean",.15,-.15))
counts <- effects$n_sites[match(sets,effects$subset)]
readr::write_tsv(effects,file.path(out,"plot_summit_effects.tsv"),num_threads = 1)
a <- ggplot(effects,aes(effect,y,colour = metric))+
  geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+
  geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .85)+geom_point(size = 2.4)+
  scale_colour_manual(values = c(total_core_logmean = blue,focal_log = orange),
     breaks = c("total_core_logmean","focal_log"),labels = c("Core fragments","Core / flank depth"))+
  scale_y_continuous(breaks = 4:1,labels = sprintf("%s (%d)",labels,counts),limits = c(.5,4.5))+
  labs(title = "A    RNA at RING1B gains",x = "Mutant minus control (log2, 95% library interval)",y = NULL)+style+
  theme(panel.grid.major.y = element_blank())

# 18v.3  Distinguish sparse from repeated detection
shown <- detection %>% filter(early == 1,late == 1,group == "R_gain",subset %in% sets[c(2,4)])
bars <- list()
for (condition in c("ctrl","mut")) {
  n <- shown$n_sites
  any <- shown[[paste0("n_",condition,"_total_any")]]
  repeated <- shown[[paste0("n_",condition,"_total_5in3")]]
  y <- ifelse(shown$subset == "distal",4,2)-as.integer(condition == "mut")
  for (i in seq_along(y)) {
    number <- c(n[i]-any[i],any[i]-repeated[i],repeated[i])
    right <- cumsum(number)/n[i]
    bars[[length(bars)+1L]] <- data.frame(subset = shown$subset[i],condition,y = y[i],n = n[i],
       tier = c("zero","sparse","repeat"),number,left = right-number/n[i],right)
  }
}
segments <- bind_rows(bars)
readr::write_tsv(segments,file.path(out,"plot_summit_detection.tsv"),num_threads = 1)
b <- ggplot(segments)+geom_rect(aes(xmin = left,xmax = right,ymin = y-.36,ymax = y+.36,fill = tier))+
  geom_text(data = filter(segments,right-left > .025),aes((left+right)/2,y,label = number,colour = tier == "repeat"),
           size = 3.2)+scale_colour_manual(values = c("TRUE" = "white","FALSE" = "#173247"),guide = "none")+
  scale_fill_manual(values = c(zero = "#DFE5EB",sparse = "#A6C3CF","repeat" = blue),
       breaks = c("zero","sparse","repeat"),labels = c("Zero","Sparse","≥5 in ≥3 libraries"))+
  scale_y_continuous(breaks = 4:1,labels = c("Distal C","Distal M","No gene ±2 kb C","No gene ±2 kb M"))+
  scale_x_continuous(labels = scales::label_percent(),expand = c(0,0))+
  labs(title = "B    Detection in the 1 kb core",x = "Fraction of summits (counts inside bars)",y = NULL)+style+
  theme(panel.grid.major.y = element_blank())

# 18v.4  Display minus-strand RNA below zero
# The coordinate is the midpoint of each 250 bp bin. The sign is for
# orientation only. The shaded band spans the 1 kb summit core.
curve <- profile %>% filter(group == "R_gain",subset %in% c("distal","distal_intergenic")) %>%
   group_by(subset,condition,strand,start) %>%
   summarise(depth = mean(depth),n = first(n),.groups = "drop") %>%
   mutate(kb = (start+125)/1000,signed_depth = ifelse(strand == "+",depth,-depth))
readr::write_tsv(curve,file.path(out,"plot_summit_profiles.tsv"),num_threads = 1)
strand_plot <- function(d,title) {
  ggplot(d,aes(kb,signed_depth,colour = condition,linetype = condition,group = interaction(condition,strand)))+
    annotate("rect",xmin = -.5,xmax = .5,ymin = -Inf,ymax = Inf,fill = "#B9CAD6",alpha = .25)+
    geom_hline(yintercept = 0,colour = "grey55")+geom_line(linewidth = .9)+
    scale_colour_manual(values = c(ctrl = orange,mut = blue),labels = c("Control","Mutant"))+
    scale_linetype_manual(values = c(ctrl = "dashed",mut = "solid"),labels = c("Control","Mutant"))+
    scale_x_continuous(expand = c(0,0))+coord_cartesian(xlim = c(-2.5,2.5))+
    labs(title = title,x = "Distance from summit (kb)",y = "Scaled aligned bases / bp\n(+ above, − below)")+style
}
c <- strand_plot(filter(curve,subset == "distal"),sprintf("C    Distal gains (%d)",counts[2]))
d <- strand_plot(filter(curve,subset == "distal_intergenic"),sprintf("D    No gene within 2 kb (%d)",counts[4]))
combined <- ((a | b)/(c | d))+plot_annotation(title = "Stranded nuclear RNA at early-only RING1B summits",
  subtitle = "Adult cerebellum, seven metadata-matched pairs. Shading marks the central 1 kb.",
  theme = theme(plot.title = element_text(face = "bold",size = 16)))
ggsave(figure,combined,width = 12,height = 8.3,device = cairo_pdf)
cat(nrow(profile),"profile positions and",nrow(effects),"effects. Saved",figure,"\n")
