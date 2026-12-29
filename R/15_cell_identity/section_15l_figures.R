# 15_cell_identity/section_15l_figures.R
# Which observations separate Eomes expression, cell mixture and local chromatin?
# Unit    Nucleus-class share, library score, interval effect or 1 kb signal bin
# Inputs  15d–g and 15i–j output tables
# Outputs 15_cell_identity/figures/15l_*.pdf and tables/plot_*.tsv
# From research/R in cleave run   Rscript 15_cell_identity/section_15l_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "15_cell_identity/tables"
fig <- "15_cell_identity/figures"
dir.create(fig,recursive = TRUE,showWarnings = FALSE)
read_table <- function(file) read.delim(file.path(out,file),quote = "",check.names = FALSE,na.strings = c("","NA"))
plot_data <- function(x,name) {
  readr::write_tsv(x,file.path(out,paste0("plot_",name,".tsv")),na = "",num_threads = 1)
  cat(name,nrow(x),"plot rows\n")
}
genotype <- c(ctrl = "#4065A8",mut = "#B84650")
ages <- c(P12 = "#246B74",adult = "#803A7A")
plain <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",plot.title = element_text(face = "bold",size = 11),
        panel.grid.minor = element_blank(),legend.title = element_blank())
stage_scale <- scale_colour_manual(values = ages,breaks = c("P12","adult"),labels = c("Early","Adult"))
genotype_scale <- scale_colour_manual(values = genotype,breaks = c("ctrl","mut"),labels = c("Control","Mutant"))

# 15l.1  Distinguish source UMIs from concentration within a class
umi <- read_table("cluster_umi.tsv.gz")
focus <- c("Eomes","Hcrtr2","Dnmt1","Samd3","Sln","Hs3st2")
selected <- umi[match(focus,umi$gene), ]
total <- rowSums(selected[-1])
shares <- data.frame(gene = factor(focus,rev(focus)),total,Granule = 100*selected$Granule/total,
                     UBC = 100*selected$UBC/total) %>% mutate(Other = 100-Granule-UBC)
dissections <- read_table("by_mouse_region.tsv")
plot_data(shares,"umi_shares")
plot_data(dissections,"regions")
bar <- tidyr::pivot_longer(shares,c("Granule","UBC","Other"),names_to = "class",values_to = "share") %>%
  mutate(class = factor(class,c("Granule","UBC","Other")))
a <- ggplot(bar,aes(share,gene,fill = class)) +
  geom_col(position = position_stack(reverse = TRUE),width = .66) +
  geom_text(data = shares,aes(x = 102,y = gene,label = format(total,big.mark = ",",trim = TRUE)),
            inherit.aes = FALSE,hjust = 0,size = 3) +
  scale_fill_manual(values = c(Granule = "#176A71",UBC = "#BC5D26",Other = "#A8B5C0")) +
  scale_x_continuous(limits = c(0,123),breaks = seq(0,100,25)) +
  labs(title = "A   Molecule sources across 611,034 nuclei",x = "Share of gene UMIs (%) with totals at right",y = NULL) + plain
b <- ggplot(dissections,aes(100*ubc_freq,g_cpm,colour = mouse)) +
  geom_point(alpha = .85,size = 2.2) +
  labs(title = "B   The 47 mouse and region groups",x = "UBCs among nuclei in the dissection (%)",
       y = "Granule Eomes (UMIs per million)") + plain

# 15l.2  Each point is one animal. Do the UBC panels follow Eomes?
rna <- read_table("scores.tsv.gz") %>% filter(panel == "Eomes") %>%
  group_by(stage,condition) %>%
  mutate(center = 2.5*(stage == "adult") + (condition == "mut"), x = center + seq(-.17,.17,length.out = n()),
         average = mean(score)) %>% ungroup()
single <- read_table("effects.tsv") %>% filter(adjust,panel %in% c("Eomes","UBC_20","Eomes_vs_UBC")) %>%
  select(stage,panel,delta,lo,hi)
six <- read_table("strong_effects.tsv") %>% filter(group == "six",method == "sum",contrast == "panel") %>%
  select(stage,panel = group,delta,lo,hi)
ids <- c("Eomes","UBC_20","six","Eomes_vs_UBC")
summary <- bind_rows(single,six) %>% mutate(stage = ifelse(stage == "p12","P12","adult"),
   y = match(panel,ids) + ifelse(stage == "P12",-.13,.13))
plot_data(rna,"eomes_animals")
plot_data(summary,"eomes_vs_markers")
c <- ggplot(rna,aes(x,score,colour = condition)) + geom_point(size = 2.6) +
  geom_segment(data = distinct(rna,center,average),inherit.aes = FALSE,
               aes(x = center-.27,xend = center+.27,y = average,yend = average),linewidth = .75) +
  scale_x_continuous(breaks = c(.5,3),labels = c("P11–12\n5 + 5 animals","Adult\n7 + 7 animals")) +
  genotype_scale + labs(title = "C   Bulk RNA by animal",x = NULL,y = "Eomes log2(normalized count + 1)") + plain
d <- ggplot(summary,aes(delta,y,colour = stage)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = lo,xmax = hi),orientation = "y",width = .1,linewidth = .7) +
  geom_point(size = 2.5) + stage_scale +
  scale_y_reverse(breaks = 1:4,labels = c("Eomes","Top 20 panel","Six-marker sum","Eomes minus top 20")) +
  labs(title = "D   Eomes versus UBC RNA markers",x = "Adjusted mutant minus control (log2, 95% interval)",y = NULL) + plain
identity <- (a | b) / (c | d) + plot_annotation(title = "Which nuclei contribute Eomes RNA?",
    subtitle = "The adult reference atlas and the Bap1 study are separate cohorts.",
    theme = theme(plot.title = element_text(face = "bold",size = 16)))
ggsave(file.path(fig,"15l_identity.pdf"),identity,width = 12.2,height = 8.7,device = cairo_pdf)

# 15l.3  Distinguish normalized chromatin intensity and DNA percentages
# Show each library and its within-mark mean. Histone units are assay specific.
tracks <- read_table("locus_libraries.tsv.gz")
dna <- read_table("locus_dna.tsv.gz")
effects <- read_table("locus_effects.tsv")
mark_order <- c("me3","ub","ac","atac")
mark_labels <- c("H3K27me3","H2AK119ub","H3K27ac","ATAC")
promoter <- tracks %>% filter(region == "promoter",scale == "log2") %>%
  transmute(track,stage,condition,mark,signal)
body <- dna %>% filter(region == "body",mark != "total") %>%
  transmute(track = sample_id,stage,condition = ifelse(condition == "control","ctrl","mut"),
            mark = paste(stage,mark,sep = "_"),signal = value)
body_effects <- effects %>% filter(region == "body",scale == "percentage_points") %>%
  mutate(y = match(mark,c("mc","hmc","total")) + ifelse(stage == "adult",.11,-.11))
library_positions <- function(rows,marks) {
  rows %>% group_by(stage,mark,condition) %>%
    mutate(center = (match(mark,marks)-1)*1.4 + .45*(condition == "mut"),
           x = center + seq(-.1,.1,length.out = n()),average = mean(signal)) %>% ungroup()
}
body_marks <- c("P12_mc","adult_mc","P12_hmc","adult_hmc")
positions <- library_positions(promoter,mark_order)
body <- library_positions(body,body_marks)
plot_data(positions,"promoter_signal")
plot_data(body,"body_modification")
plot_data(body_effects,"body_contrasts")
show_libraries <- function(rows,labels,title,y) {
  ggplot(rows,aes(x,signal,colour = condition)) + geom_point(size = 2,alpha = .9) +
    geom_segment(data = distinct(rows,center,average),inherit.aes = FALSE,
                 aes(x = center-.17,xend = center+.17,y = average,yend = average),linewidth = .8) +
    scale_x_continuous(breaks = (seq_along(labels)-1)*1.4+.225,labels = labels) +
    scale_y_continuous(limits = c(0,NA)) + genotype_scale + labs(title = title,x = NULL,y = y) + plain
}
a <- show_libraries(filter(positions,stage == "P12"),mark_labels[1:3],
                    "A   P12 promoter, 4 + 4 per mark","Normalized intensity")
b <- show_libraries(filter(positions,stage == "adult"),mark_labels,
                    "B   Adult promoter, 4 to 6 per group","Normalized intensity")
c <- show_libraries(body,c("P12\n5mCG","Adult\n5mCG","P12\n5hmCG","Adult\n5hmCG"),
                    "C   Gene body, four pools per genotype and age","Mean modification (%)")
d <- ggplot(body_effects,aes(delta,y,colour = stage)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_errorbar(aes(xmin = lo,xmax = hi),orientation = "y",width = .1,linewidth = .7) +
  geom_point(size = 2.7) + stage_scale +
  scale_y_reverse(breaks = 1:3,labels = c("5mCG","5hmCG","Sum")) +
  labs(title = sprintf("D   Gene body, %d common CpGs",unique(body_effects$ncg)),
       x = "Mutant minus control (percentage points, 95% interval)",y = NULL) + plain
locus <- (a | b) / (c | d) + plot_annotation(title = "Eomes promoter acetylation drops at both ages",
   subtitle = "Individual libraries and group means. Chromatin signal scales differ between assays.",
   theme = theme(plot.title = element_text(face = "bold",size = 16)))
ggsave(file.path(fig,"15l_locus.pdf"),locus,width = 12.2,height = 8.4,device = cairo_pdf)
