# 23_peak_coordinates/section_23co17_peak_figure.R
# Where does restoring the first base change a multiple-testing decision?
# Unit    one tested peak under one of 11 adult normalizations and two designs
# Inputs  23co09 model tallies and paired threshold changes under corrected support
# Outputs the plotted classifications, FDR values and figures/peak_decisions.pdf and .png
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co17_peak_figure.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
library(ggplot2)
library(patchwork)
source("24_normalization/method_labels.R")
figures <- "23_peak_coordinates/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
marks <- c("H2AK119ub","H3K27ac","H3K27me3")
cutoff <- .05
palette <- c("#1A687E","#C76A2E")
small <- theme_minimal(base_size=10.5)+theme(
   panel.grid.minor=element_blank(),panel.spacing=grid::unit(15,"pt"),strip.text=element_text(face="bold"),
   legend.position="bottom",legend.title=element_blank(),legend.margin=margin(1,1,1,1),
   text=element_text(colour="#243141"),axis.text=element_text(colour="#364556"),
   plot.title=element_text(face="bold",size=12),plot.title.position="plot",
   plot.margin=margin(6,9,6,9))

# 23co17.1  Show count changes within each fitted family ----
# Keep the corrected track assignment and exact eligibility in both
# versions. Each symbol counts the sites that moved across the cutoff
# in that model. The two designs need not change at the same sites.
fits <- fread(file.path(summary_dir,"normalization_peak_models.tsv"))[analysis=="exact"]
methods <- adult_methods[adult_methods %in% fits$method]
fits[,assay:=factor(mark,levels=marks)]
fits[,reference:=factor(display[method],levels=rev(unname(display[methods])))]
fits[,model:=factor(design,levels=c("genotype","unit_genotype"),
                      labels=c("Genotype only","Adjusted for collection date"))]
print(fits[method=="M1_depth",.(mark,design,tested,changed)])
write_precise(fits,file.path(summary_dir,"plot_peak_tallies.tsv"))
counts <- ggplot(fits,aes(changed,reference,colour=model,shape=model))+
    geom_point(position=position_dodge(width=.45,orientation="y"),size=2.35)+
    facet_wrap(~assay,nrow=1)+
    scale_colour_manual(values=palette)+scale_shape_manual(values=c(16,17))+
    scale_x_continuous(breaks=seq(0,max(fits$changed),2),limits=c(0,max(fits$changed)),
                       expand=expansion(add=.45))+
    labs(title="A    Calls gained or lost at a 5% false discovery rate",
         x="Peaks crossing the threshold in one model",y=NULL)+small

# 23co17.2  Do only peaks with additional fragments cross? ----
# Dispersion estimation, scale factors and BH adjustment involve other
# intervals too. Circle or cross identifies local count change. All
# values below use unrounded adjusted P values.
changes <- fread(file.path(summary_dir,"normalization_peak_decisions.tsv.gz"))
points <- changes[analysis=="exact" & changed_FDR==TRUE]
points[,assay:=factor(mark,levels=marks)]
points[,local:=ifelse(extra_midpoints==0,"Unchanged peak counts","Additional midpoints")]
print(points[,.(crossings=.N,peaks=uniqueN(.SD,by=c("chrom","workbook_start","end"))),by=.(assay,local)])
counts_by_mark <- points[,.(events=.N,unchanged=sum(extra_midpoints==0L)),by=mark]
counts_by_mark[,heading:=sprintf("%s\n%d of %d at unchanged counts",mark,unchanged,events)]
titles <- setNames(counts_by_mark$heading,counts_by_mark$mark)
points[,heading:=factor(titles[mark],levels=unname(titles[marks]))]
write_precise(points[,!"heading"],file.path(summary_dir,"plot_peak_fdr.tsv"))
write_precise(counts_by_mark[,!"heading"],file.path(summary_dir,"plot_crossing_counts.tsv"))
threshold <- ggplot(points,aes(FDR_before,FDR_after,colour=local,shape=local))+
    geom_vline(xintercept=cutoff,linewidth=.45,colour="#546879")+
    geom_hline(yintercept=cutoff,linewidth=.45,colour="#546879")+
    geom_point(size=2,alpha=.75)+facet_wrap(~heading,nrow=1)+
    scale_colour_manual(values=setNames(palette,c("Additional midpoints","Unchanged peak counts")))+
    scale_shape_manual(values=c("Additional midpoints"=16,"Unchanged peak counts"=4))+
    scale_x_continuous(breaks=c(.046,.050,.054,.058),labels=function(x)sprintf("%.3f",x))+
    scale_y_continuous(breaks=seq(.045,.065,.005),labels=function(x)sprintf("%.3f",x))+
    labs(title="B    Adjusted P values at the crossings",
         x="Before restoring the first base",y="After restoring the first base")+small
figure <- (counts/threshold)+plot_layout(heights=c(1.15,1))+
  plot_annotation(title="How peak starts affect the adult chromatin contrasts",
    subtitle="Each comparison holds the library assignment and normalization rule fixed.",
    caption="Only threshold crossings appear in B. A peak can cross in several models.",
    theme=theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=11),
                plot.caption=element_text(hjust=0),plot.margin=margin(10,14,10,14)))
ggsave(file.path(figures,"peak_decisions.pdf"),figure,width=10,height=8.6,device=cairo_pdf)
ggsave(file.path(figures,"peak_decisions.png"),figure,width=10,height=8.6,dpi=180)
cat("Saved the three plot tables in",summary_dir,"and peak_decisions in",figures,"\n")
