# 18_local_rna/section_18x_candidate_figure.R
# How do candidate RNA increases align with exons and the two genomic strands?
# Unit    A library or genotype mean in one 250 bp profile bin
# Inputs  18s–u candidate context, complete exon models and profiles
# Outputs 18_local_rna/figures/18x_tile_cases.pdf and tables/plot_case_*.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18x_candidate_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "18_local_rna/tables"
figure <- "18_local_rna/figures/18x_tile_cases.pdf"
cases <- read.delim(file.path(out,"tile_cases.tsv.gz"))
profiles <- read.delim(file.path(out,"tile_case_profiles.tsv.gz"))
annotations <- read.delim(file.path(out,"tile_case_annotation_M25.tsv.gz"))
titles <- c(w30673 = "A    Csmd2, annotated exon",w96430 = "B    Foxn3, intronic",
            w15599 = "C    Intergenic, H3K4me3 gain alone",w27403 = "D    Astn2, antisense candidate")
blue <- "#22537D"
orange <- "#B64D27"

# 18x.1  Orient the profile signs without moving genomic coordinates
# Each library contributes one estimate per strand and bin. Restrict
# positions to 2.5 kb on either side of the tile center.
points <- profiles %>% filter(site_id %in% names(titles),start >= -2500,end <= 2500) %>%
  mutate(kb = (start+125)/1000,signed_depth = ifelse(strand == "+",scaled_depth,-scaled_depth))
means <- points %>% group_by(site_id,strand,condition,kb) %>%
  summarise(mean_depth = mean(signed_depth),n_libraries = n(),.groups = "drop")
stopifnot(all(means$n_libraries == 7))
labels <- cases[match(names(titles),cases$site_id),c("site_id","chrom","start","end","center","ctrl_frag_raw",
                                                "mut_frag_raw","total_adult11")]
labels$title <- unname(titles)
labels$details <- sprintf("Core fragments %d to %d   |   Adult DNA %+.1f pp",
                          labels$ctrl_frag_raw,labels$mut_frag_raw,labels$total_adult11)

# 18x.2  Show every overlapping M25 exon, clipped to the panel
# Repeated transcript annotations darken their shared portions. The wider
# pale band indicates the 500 bp core used in the candidate screen.
exons <- annotations %>% filter(kind == "exon") %>%
  inner_join(select(labels,site_id,chrom,center),by = "chrom",relationship = "many-to-many") %>%
  filter(start < center+2500,end > center-2500) %>%
  mutate(left_kb = pmax(-2.5,(start-center)/1000),right_kb = pmin(2.5,(end-center)/1000))
readr::write_tsv(points,file.path(out,"plot_case_libraries.tsv"),num_threads = 1)
readr::write_tsv(means,file.path(out,"plot_case_curves.tsv"),num_threads = 1)
readr::write_tsv(exons,file.path(out,"plot_case_exons.tsv"),num_threads = 1)
readr::write_tsv(labels,file.path(out,"plot_case_labels.tsv"),num_threads = 1)

# 18x.3  Retain the individual libraries behind the signed mean curves
case_profile <- function(id) {
  info <- labels[labels$site_id == id, ]
  location <- sprintf("%s  %s–%s bp",info$chrom,format(info$start,big.mark = ",",scientific = FALSE),
                      format(info$end,big.mark = ",",scientific = FALSE))
  ggplot(filter(points,site_id == id),aes(kb,signed_depth,colour = condition))+
    annotate("rect",xmin = -.25,xmax = .25,ymin = -Inf,ymax = Inf,fill = "#B9CAD6",alpha = .35)+
    geom_rect(data = filter(exons,site_id == id),aes(xmin = left_kb,xmax = right_kb,ymin = -Inf,ymax = Inf),
              inherit.aes = FALSE,fill = "#617D90",alpha = .1)+
    geom_hline(yintercept = 0,colour = "grey55")+
    geom_line(aes(group = interaction(sample,strand)),linewidth = .4,alpha = .18)+
    geom_line(data = filter(means,site_id == id),
              aes(y = mean_depth,linetype = condition,group = interaction(strand,condition)),linewidth = .9)+
    scale_colour_manual(values = c(ctrl = orange,mut = blue),labels = c("Control","Mutant"))+
    scale_linetype_manual(values = c(ctrl = "dashed",mut = "solid"),labels = c("Control","Mutant"))+
    coord_cartesian(xlim = c(-2.5,2.5))+
    labs(title = info$title,subtitle = info$details,x = paste(location,"  |  Distance from center (kb)"),
         y = "Scaled aligned bases / bp\n(+ above, − below)")+
    theme_minimal(base_size = 10.5)+theme(panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold",size = 12),legend.position = "bottom",legend.title = element_blank(),
      plot.margin = margin(8,12,7,7))
}
csmd2 <- case_profile("w30673")
foxn3 <- case_profile("w96430")
intergenic <- case_profile("w15599")
astn2 <- case_profile("w27403")
combined <- ((csmd2 | foxn3)/(intergenic | astn2))+plot_layout(guides = "collect")+
  plot_annotation(title = "Strand-specific RNA in four selected windows",
    subtitle = "Thin lines show individual libraries. Shading marks the 500 bp core and overlapping M25 exons.",
    theme = theme(plot.title = element_text(face = "bold",size = 16))) & theme(legend.position = "bottom")
ggsave(figure,combined,width = 12.2,height = 8.3,device = cairo_pdf)
cat(nrow(points),"profile measurements and",nrow(exons),"exon segments. Saved",figure,"\n")
