# 29_joint/section_29j09_joint_figure.R
# How common are new H3K27me3 peaks in each group, and does the signal contrast transfer?
# Unit    one of nine groups, a cumulative proportion or a per-pair measured difference
# Inputs  29j08 plotting tables, including the first and later empirical curves
# Outputs 29_joint/figures/joint.pdf, joint.png and initial_curve.pdf
# From research/R in mariner_env run
# Rscript 29_joint/section_29j09_joint_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
tables <- "29_joint/tables"
out <- "29_joint/figures"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
cells <- fread(file.path(tables,"joint_heatmap.tsv"))
survival <- fread(file.path(tables,"survival_plot.tsv"))
previous <- fread(file.path(tables,"initial_survival.tsv"))
counts <- fread(file.path(tables,"survival_denominators.tsv"))
paired <- fread(file.path(tables,"paired_plot.tsv"))
estimates <- fread(file.path(tables,"paired_summary.tsv"))
ink <- "#182F43"
teal <- "#126879"
berry <- "#872E59"
quiet <- "#506375"
pale <- "#DEEAEE"
style <- theme_minimal(base_size=11) +
  theme(text=element_text(colour=ink),panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour=pale,linewidth=.35),
        plot.title=element_text(size=13,face="bold",margin=margin(b=4)),
        plot.subtitle=element_text(size=10,colour=quiet,margin=margin(b=8)),
        axis.text=element_text(colour=ink),axis.title=element_text(size=10),
        plot.margin=margin(12,14,10,14),plot.title.position="plot")

# 29j09.1  The same groups have different signal and event readouts ----
# The mean log-scale change and the percentage reaching a peak use
# separate scales. Retain both denominators inside the display.
matrix_plot <- function(data,rate=FALSE) {
  d <- copy(data)
  if (rate) {
    d[,value:=percent]
    d[,label:=sprintf("%.2f%%",value)]
    d[,annotation:=sprintf("%d / %d sites",new,n)]
    limits <- c(0,6)
    colours <- c("#FCF6F8","#E4B2C8",berry)
    title <- "B     New adult H3K27me3 peaks"
    subtitle <- "Mutant consensus overlap at the H2AK119ub summit"
  } else {
    d[,value:=mean_log2]
    d[,label:=sprintf("%+.2f",value)]
    d[,annotation:=sprintf("n = %d",n)]
    limits <- c(.2,.95)
    colours <- c("#F1F6F8","#AAD8D7",teal)
    title <- "A     Mean adult H3K27me3 response"
    subtitle <- "Mutant minus control in mean log2(1 + signal) across 4,001 bp"
  }
  d[,text:=ifelse((value-limits[1])/diff(limits)>.77,"white",ink)]
  ggplot(d,aes(k36,early)) +
    geom_tile(aes(fill=value),colour="white",linewidth=1.1) +
    geom_text(aes(y=early+.12,label=label,colour=text),size=5,fontface="bold") +
    geom_text(aes(y=early-.19,label=annotation,colour=text),size=3.2) +
    scale_fill_gradientn(colours=colours,limits=limits,guide="none") + scale_colour_identity() +
    scale_x_continuous(breaks=1:3,labels=c("Low","Middle","High"),expand=c(0,0)) +
    scale_y_continuous(breaks=1:3,labels=c("Low","Middle","High"),expand=c(0,0)) +
    labs(title=title,subtitle=subtitle,x="Adult H3K36me2 change",y="P12 H3K27me3 change") +
    style + theme(panel.grid=element_blank())
}
panel_a <- matrix_plot(cells)
panel_b <- matrix_plot(cells,TRUE)

# 29j09.2  Display full empirical support before interpreting the threshold ----
# The original step curve uses the left limit at a measured level.
# A vertical line marks the tenth percentile of training reference peaks.
curves <- function(d,first=FALSE) {
  cutoff <- unique(counts$reference_tenth)
  palette <- setNames(c(berry,teal),counts$group)
  ggplot(d,aes(level,fraction,colour=group)) +
    geom_step(direction="vh",linewidth=.9) +
    annotate("segment",x=cutoff,xend=cutoff,y=0,yend=if (first) 1 else .59,
             colour=quiet,linetype="dashed",linewidth=.5) +
    annotate("text",x=cutoff*1.12,y=.51,label="Reference\n10th percentile",colour=quiet,hjust=0,size=3) +
    scale_x_log10(breaks=c(.01,.03,.1,.3,1,2),labels=c("1%","3%","10%","30%","100%","200%")) +
    scale_y_continuous(breaks=0:4/4,labels=scales::label_percent()) +
    scale_colour_manual(values=palette,labels=paste0(counts$group,"  (n = ",counts$n,")"),name=NULL) +
    coord_cartesian(xlim=c(.004,2.6),ylim=c(0,1),expand=FALSE) +
    labs(title="C     Fraction reaching reference signal",subtitle="Adult mutant height relative to the historical peak median",
         x="Fraction of reference median",y="Sites at or above threshold") +
    style + theme(legend.position="inside",legend.position.inside=c(.98,.98),
         legend.justification=c(1,1),legend.background=element_rect(fill="white",colour=NA),
         legend.text=element_text(size=8.4),legend.key.height=grid::unit(.4,"cm"))
}
panel_c <- curves(survival)

# 29j09.3  Separate paired-library points from their mean and interval ----
location <- c(training=3L,holdout=2L,all=1L)
paired[,position:=location[group]+c(-.185,-.12,-.185,-.12)[track_pair]]
estimates[,position:=location[group]+.07]
panel_d <- ggplot(estimates,aes(ratioD,position)) +
  geom_vline(xintercept=0,colour=quiet) +
  geom_errorbar(aes(xmin=ratio_low,xmax=ratio_high),orientation="y",width=.12,linewidth=.65,colour=ink) +
  geom_point(size=2.8,colour=ink) +
  geom_point(data=paired,shape=21,fill=berry,colour="white",size=2.7,stroke=.35) +
  geom_text(aes(x=2.14,label=sprintf("%+.2f",ratioD)),fontface="bold",colour=ink,size=3.5) +
  scale_x_continuous(limits=c(-.12,2.45),breaks=seq(0,2,.5)) +
  scale_y_continuous(breaks=1:3,labels=c("All 19","5 held out","14 training"),limits=c(.57,3.5)) +
  labs(title="D     Difference after location matching",subtitle="Four adult pairs in purple, mean and 95% paired t interval in navy",
       x="Change in log2(high P12, low K36 / opposite corner)",y=NULL) +
  style + theme(panel.grid.major.y=element_blank())
combined <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_annotation(title="Which active H2AK119ub gains acquire H3K27me3?",
   subtitle="4,752 adult sites in cerebellum    |    Tertiles learned on 14 autosomes and applied to five more",
   caption="All sites lack a control H3K27me3 peak. The two extreme groups are compared at similar H2AK119ub and H3K27ac changes.",
   theme=theme(plot.title=element_text(size=19,face="bold",colour=ink),
     plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(size=10,hjust=0,colour=quiet),
     plot.margin=margin(15,20,14,20)))
ggsave(file.path(out,"joint.pdf"),combined,device=cairo_pdf,width=13.4,height=9.5,bg="white")
ggsave(file.path(out,"joint.png"),combined,width=13.4,height=9.5,dpi=170,bg="white")
ggsave(file.path(out,"initial_curve.pdf"),curves(previous,TRUE),device=cairo_pdf,width=6.7,height=4.4,bg="white")
cat("Saved the four-panel comparison and historical curve in",out,"\n")
