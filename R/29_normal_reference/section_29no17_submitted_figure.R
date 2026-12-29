# 29_normal_reference/section_29no17_submitted_figure.R
# Why does H3K27me1 track RNA by rank more strongly than by linear correlation?
# Unit    one submitted row in the scatter, one RNA group in the median panel
# Inputs  29no16 figure points, group summaries and correlations
# Outputs 29_normal_reference/figures/ normal_source and earlier title, PDF and PNG
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no17_submitted_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
inputs <- "29_normal_reference/tables"
out <- "29_normal_reference/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
points <- fread(file.path(inputs,"parmar_figure8_points.tsv.gz"),dec=".")
groups <- fread(file.path(inputs,"parmar_figure8_plot.tsv"),dec=".")
fit <- fread(file.path(inputs,"parmar_figure8_correlations.tsv"),dec=".")[
                    group=="all" & H3K27me1=="mean" & RNA=="mean"]
ink <- "#17293B"
muted <- "#46586C"
blue <- "#1B6D80"
gold <- "#B9561E"
plum <- "#86345F"
style <- theme_minimal(base_size=11,base_family="DejaVu Sans")+
  theme(text=element_text(colour=ink),panel.grid.minor=element_blank(),
    panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="#DAE4ED",linewidth=.35),
    plot.title=element_text(face="bold",size=13),plot.title.position="plot",
    plot.subtitle=element_text(colour=muted,margin=margin(b=11)),axis.text=element_text(colour=ink),
    plot.margin=margin(10,15,12,13),legend.position="top",legend.title=element_blank())
stopifnot(nrow(fit)==1L,nrow(points)==sum(groups$n),all(points$excel_row==seq_len(nrow(points))+1L))

# 29no17.1  Keep the high RNA observations visible in the original units ----
# All rows are present, including blank gene names. A large
# cluster near zero is hard to interpret on this linear scale.
label <- sprintf("Pearson r = %.3f\nSpearman ρ = %.3f",fit$pearson,fit$spearman)
a <- ggplot(points,aes(mean_me1,mean_RNA))+
    geom_point(colour=blue,alpha=.45,size=1.45,shape=16)+
    annotate("text",x=Inf,y=Inf,label=label,hjust=1.16,vjust=1.5,colour=ink,
             family="DejaVu Sans",fontface="bold",size=3.9)+
    scale_x_continuous(limits=c(-1200,1.04*max(points$mean_me1)),breaks=seq(0,80000,20000),
                       labels=scales::label_comma(),expand=expansion())+
    scale_y_continuous(limits=max(points$mean_RNA)*c(-.02,1.07),breaks=seq(0,3500,500),
                       labels=scales::label_comma(),expand=expansion())+
    labs(title="A   All observations in the submitted units",
        subtitle="Each point averages the two columns per assay.",
        x="Gene body H3K27me1 signal",y="Exonic RNA abundance")+style

# 29no17.2  Show each individual column in the same positive-RNA deciles ----
# The bars are the middle half of the observed H3K27me1
# distribution. They do not represent confidence intervals.
stat_labels <- c("Median of means","Column 1","Column 2")
medians <- rbind(groups[,.(x=group,y=me1_median,label=stat_labels[1L])],
                 groups[,.(x=group-.23,y=me1_1,label=stat_labels[2L])],
                 groups[,.(x=group+.23,y=me1_2,label=stat_labels[3L])])
medians[,label:=factor(label,levels=stat_labels)]
b <- ggplot(groups,aes(group,me1_median))+
    geom_vline(xintercept=.5,colour=muted,linetype=2,linewidth=.4)+
    geom_linerange(aes(ymin=me1_p25,ymax=me1_p75),colour="#A8C6D7",linewidth=2.7)+
    geom_line(colour=ink,linewidth=.68)+
    geom_point(data=medians,aes(x,y,fill=label,shape=label),colour="white",size=3.2,stroke=.44)+
    scale_shape_manual(values=c(21,22,24))+
    scale_fill_manual(values=c(ink,gold,plum))+
    scale_x_continuous(limits=c(-.6,10.6),breaks=0:10,labels=c("Zero",as.character(1:10)),expand=expansion())+
    scale_y_continuous(limits=c(0,8600),breaks=seq(0,8000,1000),labels=scales::label_comma(),expand=expansion())+
    labs(title="B   The same observations grouped by RNA",
         subtitle="Wide bars span the middle 50% of the H3K27me1 values.",
         x="RNA decile among positive observations",y="Gene body H3K27me1 signal")+style

# 29no17.3  Preserve the earlier title separately ----
# The median falls in the highest positive decile. The
# revised title avoids suggesting a monotone plateau.
titles <- c(normal_source="H3K27me1 varies nonlinearly with RNA abundance",
     normal_source_earlier="H3K27me1 rises with low RNA abundance, then levels off")
caption <- paste("The zero group contains 3,656 observations. Each positive decile contains 1,176 or 1,177 observations.",
  "Squares and triangles give the separate H3K27me1 column medians within those groups.",sep="\n")
for (name in names(titles)) {
  figure <- a+b+plot_annotation(title=titles[[name]],
      subtitle="Normal adult mouse cerebellum   ·   15,419 rows from Parmar et al., S3 Table, sheet 8C",
      caption=caption,theme=theme(text=element_text(family="DejaVu Sans"),
           plot.title=element_text(size=18,face="bold",colour=ink),
           plot.subtitle=element_text(size=12,colour=muted),plot.caption=element_text(hjust=0,size=10,colour=muted),
           plot.margin=margin(18,18,15,18)))
  ggsave(file.path(out,paste0(name,".pdf")),figure,width=13.4,height=6.5,bg="white",device=cairo_pdf)
  ggsave(file.path(out,paste0(name,".png")),figure,width=13.4,height=6.5,bg="white",dpi=160)
}
cat("Saved both title versions in",out,"\n")
