# 87_activity_limits/section_87u16_decile_figure.R
# How consistently does normal acetylation predict the response of the two marks?
# Unit: relative log2 change in an activity decile, per split or averaged across dates.
# Inputs: 87u14 split_curves.tsv, figure_deciles.tsv and clipping.tsv.
# Outputs: figures/curves.pdf, curves.png, curves_first.pdf and curves_second.pdf.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u16_decile_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
folder <- "87_activity_limits/figures"
split_values <- read.delim(file.path(folder,"split_curves.tsv"))
means <- read.delim(file.path(folder,"figure_deciles.tsv"))
limits <- read.delim(file.path(folder,"clipping.tsv"))
ink <- "#172E42"
colour <- c(P12="#216B8D",adult="#8B477F")
age_labels <- c(P12="P12",adult="Adult")

# 1. Follow the full set of distal Frank sites in acetylation.
# The vertical scale is log2 mutant/control minus its within-date
# mean over bins. Individual dates use a thinner dashed line.
frank_ac <- filter(split_values,panel=="frank",mark=="ac")
frank_means <- filter(means,panel=="frank",mark=="ac")
print(frank_means)
print(filter(limits,clipped_first) %>% select(panel,age,mark,ac_hold,bin,shift_centered))
draw_panel <- function(rows,average,heading,range) {
  ggplot(rows,aes(bin,shift_centered,colour=age))+
    geom_hline(yintercept=0,colour="#596F7D",linetype="dashed",linewidth=.4)+
    geom_line(aes(group=ac_hold),alpha=.55,linetype="dashed",linewidth=.44)+
    geom_line(data=average,aes(y=mean_shift),linewidth=1)+
    geom_point(data=average,aes(y=mean_shift,shape=age),size=2.4)+
    scale_colour_manual(values=colour,labels=age_labels,breaks=names(colour))+
    scale_shape_manual(values=c(P12=16,adult=15),labels=age_labels,breaks=names(colour))+
    scale_x_continuous(breaks=1:10)+scale_y_continuous(breaks=seq(-.8,.6,.2))+
    coord_cartesian(xlim=c(.6,10.4),ylim=range,expand=FALSE)+
    labs(title=heading,x="Control H3K27ac decile",y="Relative log₂ change",colour=NULL,shape=NULL)+
    theme_classic(base_size=11)+theme(axis.line=element_line(colour="#768590",linewidth=.35),
        panel.grid.major.y=element_line(colour="#E2E8EB",linewidth=.3),axis.text=element_text(colour=ink),
        axis.title=element_text(colour=ink),plot.title=element_text(colour=ink,face="bold",size=11.7,
             margin=margin(b=9)),plot.margin=margin(4,12,7,8))
}

# 2. The original draft truncated a single held-out curve. The
# corrected axes retain every sample. Within a panel the two ages
# and both assays use the same y limits. Panels use different ranges.
for (version in c("curves","curves_second","curves_first")) {
  first <- version=="curves_first"
  fr <- if (first) c(-.72,.59) else c(-.84,.62)
  at <- if (first) c(-.48,.52) else c(-.50,.65)
  A <- draw_panel(frank_ac,frank_means,"A    H3K27ac center   /   84,977 distal DNase sites",fr)
  B <- draw_panel(filter(split_values,panel=="frank",mark=="ub"),filter(means,panel=="frank",mark=="ub"),
              "B    H2AK119ub 1–3 kb   /   84,977 distal DNase sites",fr)
  C <- draw_panel(filter(split_values,panel=="lineage",mark=="ac"),filter(means,panel=="lineage",mark=="ac"),
              "C    H3K27ac center   /   36,419 P14-active atlas sites",at)
  D <- draw_panel(filter(split_values,panel=="lineage",mark=="ub"),filter(means,panel=="lineage",mark=="ub"),
              "D    H2AK119ub 1–3 kb   /   36,419 P14-active atlas sites",at)
  heading <- "Control acetylation predicts the relative H2AK119ub response at both ages"
  if (first) heading <- "Earlier layout   /   H2AK119ub tracks control activity more consistently than H3K27ac loss"
  if (version=="curves_second") heading <- paste("Revised layout   /",heading)
  note <- paste("Dashed curves show collection splits. Solid curves give their equal-weight mean after centering each split across its deciles.",
      "Libraries per genotype at P12 and adult are 4 and 5 for H3K27ac, 4 and 6 for H2AK119ub. The ubiquitin splits reuse libraries.",
      "Changes are mutant minus control in relative library share. The two rows have different vertical ranges.",sep="\n")
  if (first) note <- paste("Historical display only. The lowest adult point in A is outside these limits.",note,sep="\n")
  figure <- (A+B+C+D+plot_layout(ncol=2,guides="collect")+
      plot_annotation(title=heading,subtitle="A separate set of control collections ranks each site. The same deciles enter both marks.",
         caption=note,theme=theme(plot.title=element_text(size=15.5,colour=ink,face="bold"),
              plot.subtitle=element_text(size=10.7,colour="#415D72",margin=margin(t=5,b=10)),
              plot.caption=element_text(size=9.6,hjust=0,colour="#415D72",lineheight=1.24),
              plot.margin=margin(12,18,12,14)))) & theme(legend.position="bottom",
                                   legend.justification="left",legend.margin=margin(0,4,0,0))
  ggsave(file.path(folder,paste0(version,".pdf")),figure,width=12.6,height=8.4,device=cairo_pdf)
  if (version=="curves") ggsave(file.path(folder,"curves.png"),figure,width=12.6,height=8.4,dpi=165)
  cat(version,nrow(split_values),"split positions and",nrow(means),"means in",folder,"\n")
}
