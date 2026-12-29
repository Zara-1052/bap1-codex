# 68_amount/section_68nm09_composition_figure.R
# How can the amount and share of 5hmCG move in opposite directions?
# Unit: percentage point change per SD of the TET preference for 5mC.
# Inputs: 68nm05 primary slopes from two eight-week cerebella.
# Outputs: figures/composition.{pdf,png} and the numerical tables and positions.
# Working directory: research/R
# Rscript 68_amount/section_68nm09_composition_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(dplyr)})
source("shared/precision.R")
folder <- "68_amount/figures"
dir.create(folder,showWarnings=FALSE)
estimates <- data.table::fread("68_amount/tables/core_slopes.tsv.gz",data.table=FALSE)
shown <- c("T","H","share_weighted")
headers <- c("Modified CG per DNA call","5hmCG per DNA call","5hmCG share of modified CG")
groups <- c("stable","gain","loss")
kind_names <- c(dyad="A    Different CpGs in the same 500 bp window",
                strand="B    Opposite strands of the same CpG")
ink <- "#183249"
colors <- c(ink,"#007970","#6754A6")
limits <- list(c(-7.25,1.3),c(-3.4,2.25),c(-.65,4.4))
ticks <- list(seq(-6,0,2),-3:2,0:4)

# 1. Keep the amount and composition terms alongside the plotted H
# slope to check the identity. Each mouse's point stays separate.
d <- estimates %>% filter(version=="primary",model=="common",predictor=="TM",group %in% groups,
                  sample %in% c("mice","CBM2","CBM3"),outcome %in% c(shown,"amount","composition"))
print(d %>% filter(group=="loss",sample=="mice") %>% select(kind,outcome,value,lo,hi))
write_precise(d,file.path(folder,"composition_figure.tsv"))
points <- d %>% filter(outcome %in% shown) %>%
  mutate(panel=match(outcome,shown),y=3L-match(group,groups)+case_when(
         sample=="CBM2"~.17,sample=="CBM3"~-.17,TRUE~0),
         label=ifelse(sample=="mice",sprintf("%+.2f",value),""),
         label_x=hi+.04*vapply(limits,diff,0)[panel])
stopifnot(nrow(points)==54L,!anyDuplicated(points[c("group","sample","panel","kind")]))
write_precise(points,file.path(folder,"composition_positions.tsv"))

# 2. Reproduce the within-panel scales. Triangles give the two mice,
# while intervals omit chromosomes from their mean. The two rows use
# separate score standardizations, as explained in 68nm06.
draw_column <- function(j) {
  a <- points %>% filter(panel==j)
  means <- a %>% filter(sample=="mice")
  individuals <- a %>% filter(sample!="mice")
  a$row <- factor(a$kind,levels=names(kind_names),labels=kind_names)
  means$row <- factor(means$kind,levels=names(kind_names),labels=kind_names)
  individuals$row <- factor(individuals$kind,levels=names(kind_names),labels=kind_names)
  group_text <- if (j==1L) c("Normal loss","Normal gain","Stable") else NULL
  ggplot(a,aes(value,y))+
    facet_wrap(~row,ncol=1)+
    geom_vline(xintercept=0,colour="#94A5B4",linewidth=.45)+
    geom_segment(data=means,aes(x=0,xend=value,yend=y),linewidth=3,alpha=.17,colour=colors[j])+
    geom_errorbar(data=means,aes(xmin=lo,xmax=hi),orientation="y",width=.14,
                  linewidth=.6,colour=colors[j])+
    geom_point(data=means,colour=colors[j],size=2.4)+
    geom_point(data=individuals,aes(shape=sample),stroke=.65,size=2.0,colour=colors[j],fill="white")+
    geom_text(data=means,aes(x=label_x,label=label),colour=colors[j],size=3.4,hjust=0,fontface="bold")+
    scale_shape_manual(values=c(CBM2=24,CBM3=25),guide="none")+
    scale_x_continuous(breaks=ticks[[j]])+scale_y_continuous(breaks=0:2,labels=group_text)+
    coord_cartesian(xlim=limits[[j]],ylim=c(-.52,2.52),expand=FALSE)+
    labs(title=headers[j],x=NULL,y=NULL)+theme_minimal(base_size=11)+
    theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
      panel.grid.major.x=element_line(colour="#DCE5ED",linewidth=.3),
      panel.spacing.y=grid::unit(1.2,"lines"),axis.text=element_text(colour=ink),
      plot.title=element_text(face="bold",colour=colors[j],hjust=.5,size=12),
      strip.text=element_text(colour=if (j==1L) ink else "transparent",size=10.3,hjust=0,face="bold"))
}
total <- draw_column(1L)
hm <- draw_column(2L)
share <- draw_column(3L)
caption <- paste("Dots show the mean across two mice with 95% genomic intervals from 19 chromosome omissions. Open triangles show CBM2 (up) and CBM3 (down).",
    "P12 and adult laboratory controls define the groups. Share slopes weight sites by modified DNA. Strand rates can come from different molecules.",sep="\n")
plot <- (total | hm | share)+plot_annotation(
   title="In regions of normal loss, a higher TET score predicts less 5hmCG but a larger share",
   subtitle="Eight-week cerebellum     •     Percentage points per SD of TET preference for 5mC     •     Each row has its own score scale",
   caption=caption,theme=theme(plot.margin=margin(15,18,14,16),
   plot.title=element_text(colour=ink,face="bold",size=16),
   plot.subtitle=element_text(colour="#516476",size=11,margin=margin(3,0,13,0)),
   plot.caption=element_text(colour="#516476",size=10,hjust=0,lineheight=1.23,margin=margin(10,0,0,0))))
ggsave(file.path(folder,"composition.pdf"),plot,width=13.7,height=7.75,device=cairo_pdf)
ggsave(file.path(folder,"composition.png"),plot,width=13.7,height=7.75,dpi=175)
cat("Saved the 90 source records, 54 plotted points and both renderings to",folder,"\n")
