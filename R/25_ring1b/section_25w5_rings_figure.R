# 25_ring1b/section_25w5_rings_figure.R
# How does the retained August differential call relate to the separate April profiles?
# Unit    A full August differential peak or a 10 bp April signal average.
# Inputs  25w4 workbook display and 25aa independently measured profiles.
# Outputs 25_ring1b/figures/occupancy.pdf and tables/figure7/ limits and clipped loci.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25w5_rings_figure.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
})
setDTthreads(1L)
source("shared/precision.R")
dir <- "25_ring1b/tables/figure7"
figures <- "25_ring1b/figures"
dir.create(figures,showWarnings=FALSE,recursive=TRUE)
data <- fread(file.path(dir,"volcano.tsv.gz"),na.strings="NA")
profiles <- fread("25_ring1b/tables/heatmaps/profiles.tsv")
colour <- c("Lost"="#27618C","Gained"="#B44529","Unchanged"="#CCCCCC")

# 25w5.1  Reproduce the workbook zoom without deleting extreme peaks ----
# The published source clips the x-axis at the 99.8th percentile
# of absolute fold changes and y at 1.05 times its 99.9th percentile.
# Use the original transformed scores for that display. Every point
# remains available in the table, including the clipped positions.
xmax <- as.numeric(quantile(abs(data$printed_fold),.998,type=7))
ymax <- as.numeric(quantile(data$minus_log10_fdr,.999,type=7))*1.05
clipped <- data[abs(printed_fold)>xmax | minus_log10_fdr>ymax]
limits <- data.table(xmin= -xmax,xmax=xmax,ymin= -.3,ymax=ymax,total=nrow(data),clipped=nrow(clipped))
print(limits)
write_precise(limits,file.path(dir,"limits.tsv"))
write_precise(clipped,file.path(dir,"clipped.tsv"))
data[,state:=factor(state,levels=c("Unchanged","Lost","Gained"))]
setorder(data,state)
counts <- table(data$state)
legend <- setNames(sprintf("%s (%s)",names(counts),formatC(counts,format="d",big.mark=",")),names(counts))
call_plot <- ggplot(data,aes(printed_fold,minus_log10_fdr,colour=state))+
  geom_point(size=.65,alpha=.78,stroke=0)+
  geom_vline(xintercept=0,linewidth=.3)+
  geom_hline(yintercept= -log10(.05),linetype="dashed",linewidth=.35,colour="grey35")+
  scale_colour_manual(values=colour,breaks=names(colour),labels=legend[names(colour)])+
  coord_cartesian(xlim=c(-xmax,xmax),ylim=c(-.3,ymax),expand=FALSE)+
  labs(title="Three August pairs",subtitle="Full peaks in the Figure 7B workbook",
       x="RING1B log2(mutant / control)",y=expression(-log[10]("FDR")),colour=NULL,
       caption=sprintf("FDR threshold 0.05. The original zoom clips %d peaks.",nrow(clipped)))+
  guides(colour=guide_legend(override.aes=list(size=2.4,alpha=1)))+
  theme_classic(base_size=10)+theme(legend.position="bottom",legend.text=element_text(size=8),
    legend.key.width=grid::unit(11,"pt"),legend.spacing.x=grid::unit(1,"pt"),
    plot.caption=element_text(size=8,hjust=0),plot.title=element_text(face="bold"))

# 25w5.2  Show the coverage by distance in a separate panel ----
# These are independent regions and the April pair uses its own
# percentile normalization. A difference between the curves describes
# this pair only. The panels keep the same y-scale across region sets.
profiles[,mark:=ifelse(grepl("K119ub",matrix),"H2AK119ub","H3K27me3")]
profiles[,direction:=ifelse(grepl("down",matrix),"Loss","Gain")]
profiles[,genotype:=ifelse(sample=="Ring1B_ctrl","Control","Mutant")]
profile_plot <- ggplot(profiles,aes(start_bp+5,direct_mean,colour=genotype))+
  geom_vline(xintercept=0,linewidth=.3,colour="grey65")+
  geom_line(linewidth=.6)+
  facet_grid(mark~direction)+
  scale_colour_manual(values=c(Control="#247163",Mutant="#7E4180"))+
  scale_x_continuous(breaks=c(-2000,0,2000),labels=c("-2","0","2"))+
  labs(title="One April pair",subtitle="Regions defined by a separate mark",
       x="Distance from centre (kb)",y="Mean scaled RING1B coverage",colour=NULL,
       caption="Pair 4 was outside the August differential test.")+
  theme_classic(base_size=10)+theme(legend.position="bottom",strip.background=element_blank(),
    strip.text=element_text(face="bold"),plot.title=element_text(face="bold"),
    plot.caption=element_text(size=8,hjust=0))
figure <- (call_plot | profile_plot)+plot_layout(widths=c(1,1.08))+
  plot_annotation(title="Adult RING1B occupancy",theme=theme(plot.title=element_text(size=15,face="bold")))
path <- file.path(figures,"occupancy.pdf")
ggsave(path,figure,width=10,height=5.5,device=grDevices::cairo_pdf)
cat("Saved",path,"\n")
