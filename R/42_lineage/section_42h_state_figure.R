# 42_lineage/section_42h_state_figure.R
# Does a uniform shift along development describe the genotype effects?
# Unit: normal state mean, lab genotype difference with interval or adult pair.
# Inputs: 42c external marker matrix, 42e chromatin and 42f DNA tables.
# Outputs: 42_lineage/figures/states.pdf and tables/figure_*.tsv
# Working directory: research/R
# Rscript 42_lineage/section_42h_state_figure.R

suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
source("42_lineage/states.R")
source("shared/precision.R")
tables <- "42_lineage/tables"
figures <- "42_lineage/figures"
dir.create(figures,showWarnings = FALSE)
read_table <- function(file) data.table::fread(file.path(tables,file),data.table = FALSE,na.strings = "NA")
labels <- c("P4–7 progenitor","P4–7 differentiating","P4–7 mature","P14 differentiating","P14 mature","P63 mature")
palette <- c("#236576","#b04725","#75588e")
theme_lab <- theme_minimal(base_size = 10.5) +
  theme(panel.grid.minor = element_blank(),legend.position = "bottom",legend.title = element_blank(),
        plot.title = element_text(face = "bold",size = 11.5),
        legend.text = element_text(size = 9), plot.margin = margin(7,8,6,8))
interval_plot <- function(x, ylabels, colours, title, xlab) {
  ggplot(x, aes(delta, position, colour = series)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
    geom_segment(aes(x = lo, xend = hi, yend = position), linewidth = .65) +
    geom_point(size = 2.3) +
    scale_y_reverse(breaks = seq_along(ylabels), labels = ylabels,
                    limits = c(length(ylabels) + .5, .5)) +
    scale_colour_manual(values = colours) + labs(title = title, x = xlab, y = NULL) + theme_lab
}

# 1. The normal reference matrix has one row per marker set, with the number
# of selected elements. Columns are equally weighted source groups from 42c.
reference <- read_table("external_marker_matrix.tsv")
activity <- read_table("external_activity.tsv.gz") %>% distinct(tag, loci)
tile <- reference %>% tidyr::pivot_longer(-tag,names_to="state",values_to="cpm") %>%
  left_join(activity,by="tag",relationship = "many-to-one") %>%
  mutate(x = match(state,postnatal), y = match(tag,postnatal))
n_loci <- activity$loci[match(postnatal,activity$tag)]
a <- ggplot(tile,aes(x,y)) + geom_tile(aes(fill = cpm),colour = "white",linewidth = .4) +
  scale_fill_gradientn(colours = c("#f3f5f8","#bbd8dc","#528898","#174265"),
                       limits = c(0,13.5), guide = "none") +
  geom_text(aes(label=sprintf("%.1f",cpm), colour = if_else(cpm > 7.7,"white","#193449")),size = 3.1) +
  scale_colour_identity() +
  scale_y_reverse(breaks = 1:6,labels = paste0(labels," (", format(n_loci, big.mark=",",trim=TRUE),")")) +
  scale_x_continuous(breaks = 1:6,labels = c("P4–7\nP","P4–7\nD","P4–7\nM","P14\nD","P14\nM","P63\nM")) +
  labs(title = "A   Each marker set peaks in its assigned state",y=NULL,x="Normal accessibility (CPM per site)") +
  theme_lab + theme(panel.grid = element_blank())

# 2. Read these labels as numerator / denominator. The last comparison
# asks about differentiating sites at different ages, holding state fixed.
targets <- data.frame(numerator=c(mature7,mature14,mature63,diff14),
                      denominator=c(progenitor,mature7,mature14,diff7), row=1:4)
pair_labels <- c("M / P, P4–7","P14 / P4–7, M","P63 / P14, M","P14 / P4–7, D")
methods <- data.frame(age=c("P12","adult","adult"),mark=c("ac","ac","atac"),
                      series = c("P12 H3K27ac","Adult H3K27ac","Adult ATAC"), offset=c(-.22,0,.22))
marks <- read_table("chromatin_effects.tsv.gz") %>%
  filter(subset == "primary", method == "ratio") %>%
  inner_join(targets, by = c("numerator","denominator"),relationship = "many-to-one") %>%
  inner_join(methods, by = c("mark","age"),relationship = "many-to-one") %>%
  mutate(position = row + offset, series = factor(series, levels = methods$series))
stopifnot(nrow(marks) == 12)
b <- interval_plot(marks,pair_labels,palette,"B   The direction depends on the transition",
                   "Mutant − control log₂ signal ratio")

# 3. Requiring common CpGs changes the numbers of eligible sites. Use
# these counts for DNA, retaining the larger set for reference accessibility.
dna <- read_table("evoc_effects.tsv.gz") %>%
  filter(subset == "primary",second == "none",first %in% postnatal)
center <- dna %>% filter(zone == "core",age == "adult") %>%
  mutate(series = factor(mark,levels = c("mc","hmc","sum"),labels = c("5mCG","5hmCG","Sum")),
         position = match(first,postnatal) + .235 * (as.integer(series) - 2))
n_dna <- center$n1[match(postnatal,center$first)]
c_plot <- interval_plot(center,paste0(labels," (",format(n_dna,big.mark=",",trim=TRUE),")"),
                        c("#b86519","#417092","#243540"),
                        "C   Both modifications rise at mature sites",
                        "Adult mutant − control at center (percentage points)")

# 4. Show all four adult sex-by-batch differences. P12 has two libraries
# per sex and genotype with no known pair assignment within sex.
spatial <- dna %>% filter(zone == "core_minus_flank",mark == "hmc",age %in% c("P12","adult")) %>%
  mutate(series = factor(age,levels=c("P12","adult"),labels=c("P12","Adult")),
         position = match(first,postnatal) + if_else(age=="adult",.16,-.16))
libraries <- read_table("evoc_libraries.tsv.gz") %>%
  filter(subset=="primary",zone=="core_minus_flank",ref_type %in% postnatal)
pool_means <- libraries %>% group_by(stage,ref_type) %>%
  summarise(observed=mean(hmc[condition=="mutant"])-mean(hmc[condition=="control"]),.groups="drop")
check <- left_join(spatial,pool_means,by=c("first"="ref_type","age"="stage"),relationship="one-to-one")
stopifnot(all(abs(check$observed - check$delta) < 1e-10))
adult_pairs <- libraries %>% filter(stage=="adult") %>% select(ref_type,sex,batch,condition,hmc) %>%
  tidyr::pivot_wider(names_from=condition,values_from=hmc) %>% arrange(ref_type,sex,batch) %>%
  group_by(ref_type) %>% mutate(difference=mutant-control,
      y=match(ref_type,postnatal)+.16+seq(-.068,.068,length.out=4)) %>% ungroup()
stopifnot(nrow(adult_pairs)==24)
d <- interval_plot(spatial,labels,palette[1:2],"D   Spatial 5hmCG separates the mature sites",
                   "Shift in center − flank 5hmCG (percentage points)") +
  geom_point(data=adult_pairs, aes(difference,y), inherit.aes=FALSE,shape=21,
             colour=palette[2],fill="white",size=1.55)
for (name in c("tile","marks","center","spatial","adult_pairs"))
  write_precise(get(name),file.path(tables,paste0("figure_",name,".tsv")))
combined <- (a | b) / (c_plot | d) + plot_annotation(
  title="Granule cell regulatory sites differ in their response to Bap1 loss",
  subtitle="Normal atlas from Sarropoulos et al. (2021)   ·   P = progenitor, D = differentiating, M = mature   ·   Site counts in parentheses",
  caption=paste("Bars show 95% intervals across libraries. Open points in D show adult sex-by-batch differences. DNA centers span ±200 bp, flanks 501–2,000 bp.",
                "Per genotype, H3K27ac used 4 P12 and 5 adult libraries, ATAC 6 adult libraries, and evoC 4 pools per age.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=16),plot.caption=element_text(hjust=0,colour="#354655"),
              plot.margin=margin(16,16,12,16)))
ggsave(file.path(figures,"states.pdf"),combined,width=12.2,height=8.9,device=cairo_pdf)
cat("Saved four panels and their data in",figures,"and",tables,"\n")
