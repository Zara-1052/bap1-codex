# 18_local_rna/section_18w_tile_figure.R
# Do dual chromatin gains coincide with more RNA, and where does DNA loss persist?
# Unit    A 500 bp tile, library-pair difference or chromosome-omission estimate
# Inputs  18e sample order, 18k–m RNA and detection, 18o DNA contribution
# Outputs 18_local_rna/figures/18w_tile_rna.pdf and tables/plot_tile_*.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18w_tile_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "18_local_rna/tables"
figure <- "18_local_rna/figures/18w_tile_rna.pdf"
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
fx <- read.delim(file.path(out,"tile_effects_exact.tsv.gz"))
libraries <- read.delim(file.path(out,"tile_libraries.tsv.gz"))
adjusted <- read.delim(file.path(out,"tile_balanced_effects.tsv.gz"))
detection <- read.delim(file.path(out,"tile_detection.tsv.gz"))
contribution <- read.delim(file.path(out,"tile_DNA_by_RNA.tsv.gz"))
flags <- c("both","k4_alone","ring_alone","neither","ac_loss")
names_on_axis <- c("Both gains","H3K4me3 only","RING1B only","Neither gain","H3K27ac loss")
blue <- "#22537D"
orange <- "#B64D27"
style <- theme_minimal(base_size = 11)+theme(panel.grid.minor = element_blank(),
   panel.grid.major.y = element_blank(),plot.title = element_text(face = "bold",size = 12),
   legend.position = "bottom",legend.title = element_blank(),legend.text = element_text(size = 9),
   plot.margin = margin(8,12,7,7))
direction_colours <- scale_colour_manual(values = c(gain = blue,loss = orange),
                                          labels = c("Normal DNA gain","Normal DNA loss"))
zero <- geom_vline(xintercept = 0,colour = "grey60",linetype = 2)

# 18w.1  Show every paired change beside the group estimate
# The last row overlaps the first four and is separated by a dashed line.
keep <- function(d) d %>%
  filter(split == 11,subset == "distal_outside_ring",normalization == "size_factor",unit == "tile",
         flag %in% flags,metric == "frag_logmean") %>%
  mutate(y = 6-match(flag,flags)+ifelse(direction == "gain",.14,-.14))
effect <- keep(fx)
pair <- keep(libraries) %>% left_join(select(meta,sample = public_name,pair,condition),
                                     by = "sample",relationship = "many-to-one") %>%
  group_by(flag,direction,pair,y) %>% summarise(delta = value[condition == "mut"]-value[condition == "ctrl"],
                                               .groups = "drop")
stopifnot(nrow(pair) == nrow(effect)*7L)
readr::write_tsv(effect,file.path(out,"plot_tile_effects.tsv"),num_threads = 1)
readr::write_tsv(pair,file.path(out,"plot_tile_pairs.tsv"),num_threads = 1)
a <- ggplot(effect,aes(effect,y,colour = direction))+zero+
  geom_hline(yintercept = 1.5,colour = "grey75",linetype = 2)+
  geom_point(data = pair,aes(delta,y),alpha = .5,shape = 1,size = 1.6)+
  geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .9)+geom_point(size = 2.6)+
  scale_y_continuous(breaks = 5:1,labels = names_on_axis)+direction_colours+
  labs(title = "A    RNA in the central 500 bp",x = "Log2 mutant / control, seven matched pairs",y = NULL)+style

# 18w.2  Contrast the matched dual gains with neither gain
# The second and third rows express local geometry. Each is a log ratio of
# mean depths before the paired comparison.
metrics <- c("frag_logmean","focal_log","outward_log")
difference <- adjusted %>% filter(split == 11,subset == "distal_outside_ring",contrast == "both_minus_neither",
     design == "add_control_RNA",group == "both_minus_neither",metric %in% metrics) %>%
  mutate(y = 4-match(metric,metrics)+ifelse(direction == "gain",.14,-.14))
readr::write_tsv(difference,file.path(out,"plot_tile_adjusted.tsv"),num_threads = 1)
b <- ggplot(difference,aes(effect,y,colour = direction))+zero+
  geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .9)+geom_point(size = 2.6)+
  scale_y_continuous(breaks = 3:1,labels = c("Central 500 bp","Core / flank","Outward / inward"))+direction_colours+
  labs(title = "B    Both gains versus neither, weighted",x = "Additional log2 effect at dual gains",y = NULL)+style

# 18w.3  Retain the complete distal denominator
sets <- c("distal_outside_ring","distal_outside_ring_intergenic_2kb")
shown <- detection %>% filter(split == 11,direction == "gain",flag == "both",subset %in% sets)
bars <- list()
for (condition in c("ctrl","mut")) {
  n <- shown$n
  detected <- shown[[paste0("n_",condition,"_frag_any")]]
  repeated <- shown[[paste0("n_",condition,"_frag_5in3")]]
  y <- ifelse(shown$subset == sets[1],4,2)-as.integer(condition == "mut")
  for (i in seq_along(y)) {
    number <- c(n[i]-detected[i],detected[i]-repeated[i],repeated[i])
    right <- cumsum(number)/n[i]
    bars[[length(bars)+1L]] <- data.frame(subset = shown$subset[i],condition,y = y[i],n = n[i],
       tier = c("zero","sparse","repeat"),number,left = right-number/n[i],right)
  }
}
segments <- bind_rows(bars)
readr::write_tsv(segments,file.path(out,"plot_tile_detection.tsv"),num_threads = 1)
c <- ggplot(segments)+geom_rect(aes(xmin = left,xmax = right,ymin = y-.36,ymax = y+.36,fill = tier))+
  geom_text(aes((left+right)/2,y,label = number,colour = tier == "repeat"),size = 3.2)+
  scale_colour_manual(values = c("TRUE" = "white","FALSE" = "#173247"),guide = "none")+
  scale_fill_manual(values = c(zero = "#DFE5EB",sparse = "#A6C3CF","repeat" = blue),
       breaks = c("zero","sparse","repeat"),labels = c("Zero","Sparse","≥5 in ≥3 libraries"))+
  scale_y_continuous(breaks = 4:1,labels = c("Distal C","Distal M","No gene ±2 kb C","No gene ±2 kb M"))+
  scale_x_continuous(labels = scales::label_percent(),expand = c(0,0))+
  labs(title = "C    Detection at dual gains during DNA gain",x = "Fraction of 500 bp tiles (counts inside bars)",y = NULL)+style

# 18w.4  Use signed arithmetic contributions from the same tiles
# These intervals describe chromosome composition. The RNA intervals in
# A and B instead summarize pair differences in adult libraries.
dna <- contribution %>% filter(split == 11,direction == "gain",flag == "both",selection == "zero_both",
                weighting == "tile",subset %in% sets,metric != "mean_difference") %>%
  mutate(y = 3-match(subset,sets)+case_when(metric == "mean_DNA_selected" ~ .14,metric == "mean_DNA_others" ~ -.14,TRUE ~ 0))
labels <- dna %>% filter(metric == "signed_fraction") %>%
  mutate(label = sprintf("%d/%d zero\n%.1f%% of deficit",n_selected,n,100*effect))
readr::write_tsv(dna,file.path(out,"plot_tile_DNA.tsv"),num_threads = 1)
d <- ggplot(filter(dna,metric != "signed_fraction"),aes(effect,y,colour = metric))+zero+
  geom_segment(aes(x = lo,xend = hi,yend = y),linewidth = .9)+geom_point(size = 2.6)+
  geom_text(data = labels,aes(x = -.45,y = y,label = label),inherit.aes = FALSE,hjust = 1,size = 3.1)+
  scale_colour_manual(values = c(mean_DNA_selected = "#748996",mean_DNA_others = blue),
    breaks = c("mean_DNA_selected","mean_DNA_others"),labels = c("Zero core RNA","Any core RNA"))+
  scale_y_continuous(breaks = 2:1,labels = c("Distal","No gene ±2 kb"),limits = c(.6,2.4))+
  coord_cartesian(xlim = c(-12.1,1))+
  labs(title = "D    DNA differences by RNA detection",x = "Adult mutant minus control modified CG (pp)",y = NULL)+style
combined <- ((a | b)/(c | d))+plot_annotation(title = "Distal 500 bp windows outside the RING1B test set",
  subtitle = "Adult nuclear RNA and DNA modification. Mark gains refer to mutant H3K4me3 and RING1B.",
  caption = "A and B show 95% library intervals. D shows chromosome-omission intervals for the normal DNA-gain group.",
  theme = theme(plot.title = element_text(face = "bold",size = 16),plot.caption = element_text(hjust = 0)))
ggsave(figure,combined,width = 12.4,height = 8.2,device = cairo_pdf)
cat(nrow(pair),"pair differences and",nrow(dna),"DNA summaries. Saved",figure,"\n")
