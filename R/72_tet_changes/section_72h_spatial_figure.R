# 72_tet_changes/section_72h_spatial_figure.R
# Do developmental histories distinguish center-versus-flank changes?
# Unit: mean response in a fixed set of anchors, plus four Bap1 pool contrasts.
# Inputs: 72a regional summaries, 72b laboratory measurements.
# Outputs: 72_tet_changes/figures/spatial.{pdf,png},
# tables/spatial_{points,pools}.tsv
# Working directory: research/R
# Rscript 72_tet_changes/section_72h_spatial_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "72_tet_changes/tables"
out <- "72_tet_changes/figures"
dir.create(out,showWarnings=FALSE)
summary <- read.delim(file.path(tables,"paired.tsv.gz"))
libraries <- read.delim(file.path(tables,"paired_libraries.tsv.gz"))
ink <- "#162D41"
blue <- "#225D8D"
red <- "#AA492A"
guide <- data.frame(
   group=c("pc_early","pc_late","frank_early","frank_late","frank_early_pc_late","frank_late_pc_early"),
   label=c("Early","Late","Early","Late","PC late / Frank early","PC early / Frank late"),
   x=c(0,1,2.55,3.55,5.2,6.4))

# 1. Each column uses identical anchors in both experiments. Only
# the last two columns require the histories to disagree at that base.
means <- summary %>% filter(support=="common",minimum==1,window=="coreMinusFlank",
                    key %in% c("pcKO_h","baKO_h")) %>%
   inner_join(guide,by="group",relationship="many-to-one") %>%
   select(group,label,key,x,n,estimate,lo,hi) %>% arrange(key,x)
stopifnot(nrow(means)==12L,all(means$n[1:6]==means$n[7:12]))
print(means)
write_precise(means,file.path(tables,"spatial_points.tsv"))

# 2. Pair the adult pools by sex and batch. Put the four observed
# differences beside their mean, with small fixed horizontal offsets.
data <- libraries %>% filter(stage=="adult",key=="h",window=="coreMinusFlank") %>%
        inner_join(guide,by="group",relationship="one-to-one")
pool <- bind_rows(lapply(1:4,function(i) {
  control <- paste0("lib",7L+i)
  mutant <- paste0("lib",11L+i)
  data.frame(group=data$group,pair=i,control,mutant,x=data$x+seq(-.22,-.08,length.out=4)[i],
             observed=data[[mutant]]-data[[control]])
}))
print(pool %>% group_by(group) %>% summarise(average=mean(observed)))
write_precise(pool,file.path(tables,"spatial_pools.tsv"))

# 3. Retain the two recorded y ranges. The intervals pertain to
# chromosomal resampling at fixed libraries. The second experiment
# also shows biological variation among the matched pairs.
points <- read.delim(file.path(tables,"spatial_points.tsv"))
pairs <- read.delim(file.path(tables,"spatial_pools.tsv"))
panel <- function(key,title,colour,limits,show_pools=FALSE) {
  d <- points[points$key==key, ]
  label <- sub(" / ","\n",d$label,fixed=TRUE)
  if (show_pools) label <- paste0(label,"\n",format(d$n,big.mark=",",trim=TRUE))
  headers <- data.frame(x=c(.5,3.05,5.8),y=limits[2]-.055*diff(limits),
                     text=c("PC ATAC","Frank H3K27ac","Opposite histories"))
  ggplot(d,aes(x,estimate))+
    geom_hline(yintercept=0,colour="#657583",linewidth=.38)+
    geom_vline(xintercept=c(1.775,4.38),colour="#D7DFE6",linewidth=.45)+
    {if (show_pools) geom_point(data=pairs,aes(x,observed),colour=colour,size=1.35,alpha=.67)}+
    geom_errorbar(aes(ymin=lo,ymax=hi),width=.09,colour=colour,linewidth=.7)+
    geom_point(size=2.9,colour=colour)+
    geom_label(aes(x=x+.15,label=sprintf("%+.1f",estimate)),size=3.1,
        hjust=0,colour=colour,fill="white",label.padding=unit(.08,"lines"),linewidth=0)+
    geom_text(data=headers,aes(x,y,label=text),colour=ink,fontface="bold",size=3.25)+
    scale_x_continuous(breaks=d$x,labels=label)+
    coord_cartesian(xlim=c(-.48,7.1),ylim=limits,expand=FALSE)+
    labs(x=NULL,y="Difference (points)",title=title)+
    theme_classic(base_size=10.5)+theme(axis.ticks.x=element_blank(),
        axis.line=element_line(linewidth=.35,colour="#738497"),axis.text=element_text(colour=ink),
        axis.title.y=element_text(margin=margin(r=8)),plot.title=element_text(face="bold",colour=ink),
        plot.margin=margin(8,12,8,12))
}
a <- panel("pcKO_h","A    Purkinje cells after Tet1, Tet2 and Tet3 loss",blue,c(-13,14))
b <- panel("baKO_h","B    Math1-Cre cerebellum after Bap1 loss",red,c(-4,6),TRUE)
plot <- (a/b)+plot_annotation(
   title="Which developmental history separates the spatial responses?",
   subtitle="Adult 5hmCG change at the center minus the change 501–2,000 bp away. Each change is mutant minus control.",
   caption=paste("Counts under B apply to both rows. Bars show 95% chromosome resampling intervals at fixed libraries.",
       "Small dots show paired adult Bap1 pool differences. The Tet knockout has one profile. Row scales differ.",sep="\n"),
   theme=theme(plot.title=element_text(face="bold",size=16,colour=ink),
       plot.subtitle=element_text(size=11,colour="#476073"),plot.caption=element_text(hjust=0,colour=ink,size=10),
       plot.margin=margin(13,18,13,18)))
ggsave(file.path(out,"spatial.pdf"),plot,width=11.2,height=7.5,device=cairo_pdf)
ggsave(file.path(out,"spatial.png"),plot,width=11.2,height=7.5,dpi=160)
cat("Saved spatial contrast and supporting data under",out,"and",tables,"\n")
