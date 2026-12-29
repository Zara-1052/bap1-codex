# 15_cell_identity/section_15m_tracks.R
# Where is the loss of modified CG relative to Eomes and Gm33460?
# Unit    One library measurement in a non-overlapping 1 kb mm10 tile
# Inputs  15i locus libraries and DNA percentages, 15j RING1B tracks
# Outputs 15_cell_identity/tables/plot_tracks*, figures/15m_tracks.pdf
# From research/R in cleave run   Rscript 15_cell_identity/section_15m_tracks.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "15_cell_identity/tables"
fig <- "15_cell_identity/figures"
left <- 118460000
right <- 118496000
tss <- 118478211
kb <- function(x) (x-tss)/1000
read_local <- function(file) read.delim(file.path(out,file),quote = "",check.names = FALSE)
marks <- c(ac = "H3K27ac",me3 = "H3K27me3",ub = "H2AK119ub",ring = "RING1B",
           mc = "5mCG (%)",hmc = "5hmCG (%)")
stages <- c("P12","adult")
genotype <- c(ctrl = "#4065A8",mut = "#B84650")

# 15m.1  Use 1 kb tiles only, never a mixture of overlapping panels
tracks <- read_local("locus_libraries.tsv.gz")
ring <- read_local("ring_libraries.tsv")
dna <- read_local("locus_dna.tsv.gz")
signals <- bind_rows(tracks,ring) %>% filter(region == "tile",mark %in% names(marks)) %>%
  select(stage,condition,track,mark,start,end,y = signal)
percentages <- dna %>% filter(region == "tile",mark %in% c("mc","hmc")) %>%
  transmute(stage,condition = ifelse(condition == "control","ctrl","mut"),
            track = sample_id,mark,start,end,y = value)
measured <- bind_rows(signals,percentages) %>% filter(start >= left,start < right)
stopifnot(!anyDuplicated(measured[c("stage","mark","track","start")]),all(measured$end - measured$start == 1000))
# Restore empty intervals as missing values rather than connecting lines
# across skipped CpG tiles. Mean curves are means of available library values.
grid <- seq(left,right-1000,1000)
all_tiles <- measured %>% group_by(stage,condition,track,mark) %>%
  tidyr::complete(start = grid) %>% ungroup() %>%
  mutate(end = start + 1000,x = kb(start+500),
         stage = factor(stage,stages),mark = factor(mark,levels = names(marks),labels = marks))
means <- all_tiles %>% group_by(stage,condition,mark,start,x) %>%
  summarise(signal = mean(y,na.rm = TRUE),n_libraries = sum(!is.na(y)),.groups = "drop")
readr::write_tsv(all_tiles,file.path(out,"plot_tracks.tsv"),num_threads = 1)
readr::write_tsv(means,file.path(out,"plot_tracks_means.tsv"),num_threads = 1)
print(count(means,stage,mark))

# 15m.2  Display both strands relative to the Eomes transcription start
# For the visual comparison, the downstream 2 kb tile pair includes 132 bp
# of the gene. See 15j for the separate non-overlap calculation.
annotation <- data.frame(gene = c("Eomes","Gm33460"),from = kb(c(tss,118489099)),
                         to = kb(c(118486132,118485558)),y = c(.7,.28))
spans <- data.frame(region = c("Flanks","Interior","Flanks"),
                    left = kb(c(118468000,118480000,118486000)),
                    right = kb(c(118470000,118486000,118488000)))
limits <- all_tiles %>% group_by(mark) %>%
  summarise(y = if (first(mark) == "5mCG (%)") 101 else 1.045*max(y,na.rm = TRUE),.groups = "drop")
limits <- bind_rows(limits,mutate(limits,y = 0))
annotation <- bind_rows(lapply(stages,function(label) transform(annotation,stage = label))) %>%
  mutate(stage = factor(stage,stages),x = ifelse(gene == "Eomes",-.4,11.4))
readr::write_tsv(annotation,file.path(out,"plot_tracks_genes.tsv"),num_threads = 1)
readr::write_tsv(spans,file.path(out,"plot_tracks_spans.tsv"),num_threads = 1)
position_scale <- scale_x_continuous(limits = kb(c(left,right)),expand = expansion(mult = 0))
gene_plot <- ggplot(annotation,aes(from,y,colour = gene)) +
  geom_segment(aes(xend = to,yend = y),arrow = grid::arrow(length = grid::unit(2,"mm")),linewidth = .85) +
  geom_text(aes(x = x,label = gene,hjust = ifelse(gene == "Eomes",1,0)),size = 3.3) +
  scale_colour_manual(values = c(Eomes = "#176A71",Gm33460 = "#8064A0"),guide = "none") +
  position_scale + coord_cartesian(ylim = c(0,1)) +
  facet_wrap(~stage,nrow = 1,labeller = as_labeller(c(P12 = "P12",adult = "Adult"))) +
  theme_void() + theme(strip.text = element_text(face = "bold",size = 12),panel.spacing = grid::unit(1,"lines"))
missing <- data.frame(stage = factor("P12",stages),mark = factor("RING1B",levels = marks),
                      x = mean(kb(c(left,right))),y = limits$y[limits$mark == "RING1B"][1] / 2)
signal_plot <- ggplot(all_tiles,aes(x,y)) +
  geom_rect(data = spans,inherit.aes = FALSE,aes(xmin = left,xmax = right,fill = region),
            ymin = -Inf,ymax = Inf,alpha = .2) +
  geom_vline(xintercept = 0,colour = "#587569",linetype = 3) +
  geom_blank(data = limits,aes(x = 0,y = y),inherit.aes = FALSE) +
  geom_line(aes(group = track,colour = condition),linewidth = .33,alpha = .28) +
  geom_line(data = means,aes(y = signal,colour = condition),linewidth = .85) +
  geom_label(data = missing,aes(x = x,y = y),label = "No P12 RING1B measurement",
             inherit.aes = FALSE,fill = "white",colour = "grey30",linewidth = 0) +
  facet_grid(mark ~ stage,scales = "free_y",switch = "y") +
  scale_y_continuous(n.breaks = 3,expand = expansion(mult = c(0,.03))) + position_scale +
  scale_colour_manual(values = genotype,labels = c("Control","Mutant"),name = NULL) +
  scale_fill_manual(values = c(Flanks = "#DEAE53",Interior = "#7EAC99"),name = NULL) +
  labs(x = "Distance from Eomes transcription start (kb)",y = NULL) +
  theme_minimal(base_size = 11) +
  theme(strip.text.x = element_blank(),strip.text.y.left = element_text(angle = 0,face = "bold"),
        strip.placement = "outside",legend.position = "bottom",panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),panel.spacing = grid::unit(1,"lines"))
panel <- (gene_plot / signal_plot) + plot_layout(heights = c(.62,7)) +
  plot_annotation(title = "Modified CG losses flank the Eomes gene body",
    subtitle = "Thin lines show libraries. Thick lines show genotype means. Chromatin signals use assay-specific units.",
    theme = theme(plot.title = element_text(size = 15,face = "bold")))
ggsave(file.path(fig,"15m_tracks.pdf"),panel,width = 12,height = 10.3,device = cairo_pdf)
