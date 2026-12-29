# 73_prefix_comparisons/section_73g_quality_figure.R
# Is the loss of C at Q20 confined to the first reads?
# Unit: one of sixteen consecutive blocks of spots per TKO DNA run.
# Inputs: 69k paired exact-hit counts before duplicate removal.
# Outputs: 73_prefix_comparisons/tables/quality_plot.tsv and figures/quality.{pdf,png}
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73g_quality_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "73_prefix_comparisons"
out <- file.path(folder,"figures")
dir.create(out,showWarnings=FALSE)
blocks <- read.delim("69_strand_index/quality/q20_blocks.tsv")
path <- file.path(folder,"tables/quality_plot.tsv")
runs <- c("SRR13665300","SRR13665299")
titles <- c("TKO BS","TKO OxBS")
ink <- "#162D41"
palette <- c(C="#AA492A",T="#225D8D")

# 1. Compare the C and T pass rates within the same read-order
# blocks. The C fraction in the lower panel uses both alleles in
# its denominator, first with the Q20 requirement and then without.
points <- blocks %>% filter(mate==1L) %>% mutate(assay=titles[match(run,runs)],
   order_pct=100*(block+.5)/16,early=block<4L,C=100*retainC,T=100*retainT,
   all_pct=100*all,after_pct=100*q20) %>%
   select(run,assay,block,order_pct,early,C,T,all_pct,after_pct,shift_pp,n,n20)
stopifnot(nrow(points)==32L,!anyDuplicated(points[c("run","block")]),
          all(abs(points$after_pct-points$all_pct-points$shift_pp)<1e-12))
print(filter(points,block %in% c(0L,3L,4L,15L)))
write_precise(points,path)

# 2. Read just the saved table to redraw both panels. The later
# sensitivity excludes the shaded quarter. Read order does not
# identify which machine or lane generated a given spot.
data <- read.delim(path)
data$assay <- factor(data$assay,levels=titles)
retention <- tidyr::pivot_longer(data,c(C,T),names_to="allele",values_to="retained")
background <- function(d) {
  ggplot(d)+
    annotate("rect",xmin=0,xmax=25,ymin=-Inf,ymax=Inf,fill="#E6EDEF")+
    facet_wrap(~assay,nrow=1)+
    scale_x_continuous(breaks=seq(0,100,25))+
    theme_classic(base_size=11)+
    theme(strip.background=element_blank(),strip.text=element_text(face="bold",size=12,colour=ink),
          panel.spacing=unit(1.6,"lines"),axis.line=element_line(colour="#75808A",linewidth=.35),
          axis.title.y=element_text(margin=margin(r=10)),axis.text=element_text(colour=ink))
}
top <- background(retention)+
   geom_line(aes(order_pct,retained,colour=allele),linewidth=.71)+
   geom_point(aes(order_pct,retained,colour=allele,shape=allele),size=2.25)+
   scale_colour_manual(values=palette)+scale_shape_manual(values=c(C=16,T=15))+
   coord_cartesian(xlim=c(0,100),ylim=c(45,101),expand=FALSE)+
   labs(x=NULL,y="Calls passing Q20 (%)",colour=NULL,shape=NULL)+
   theme(axis.text.x=element_blank(),legend.position="inside",legend.position.inside=c(.414,.15),
         legend.direction="horizontal",legend.background=element_blank())
bottom <- background(data)+geom_hline(yintercept=0,colour="#657583",linewidth=.38)+
   geom_line(aes(order_pct,shift_pp),colour="#11746B",linewidth=.71)+
   geom_point(aes(order_pct,shift_pp),colour="#11746B",size=2.1)+
   coord_cartesian(xlim=c(0,100),ylim=c(-14,1),expand=FALSE)+
   labs(x="Order in archive (%)",y="C fraction change (points)")+
   theme(strip.text=element_blank())
graph <- (top/bottom)+plot_annotation(
  title="Q20 preferentially excludes C calls early in both TKO libraries",
  subtitle="R1 exact genomic hits with a mapped mate, before removing repeated fragment endpoints",
  caption=paste("Each point covers 1/16 of the spots. Change is the observed C percentage with Q20 minus the percentage without it.",
                "Shading marks the first quarter. BS and OxBS sample different sets of cytosines.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",colour=ink,size=16),
     plot.subtitle=element_text(size=11,colour="#476073"),plot.caption=element_text(hjust=0,size=10,colour=ink),
     plot.margin=margin(13,18,13,18)))
ggsave(file.path(out,"quality.pdf"),graph,width=10.6,height=6.7,device=cairo_pdf)
ggsave(file.path(out,"quality.png"),graph,width=10.6,height=6.7,dpi=160)
cat("Plotted",nrow(data),"blocks in",out,"\n")
