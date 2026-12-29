# 68_orientation/section_68no09_orientation_figure.R
# Does agreement of the two enzyme preference scores predict a change of side?
# Unit: mean matched site rate (%) and preferred minus partner (percentage points).
# Inputs: 68no05 tables for chromosomes 5–19, with each animal's measured gaps.
# Outputs: figures/orientation.pdf, orientation.png and orientation_positions.tsv.
# Working directory: research/R
# Rscript 68_orientation/section_68no09_orientation_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("shared/precision.R")
folder <- "68_orientation/figures"
d <- read.delim(file.path(folder,"orientation_figure.tsv"))
ink <- "#183249"
colors <- c(T=ink,M="#A74529",H="#007970")
groups <- c("both gain","both loss","opposed gain","opposed loss")
labels <- c("Same strand","Opposite strands")
ticks <- c(3.65,2.64,1.155,.145)
style <- theme_minimal(base_size=11)+theme(
    plot.title=element_text(colour=ink,size=13,face="bold"),
    axis.text=element_text(colour=ink),axis.title=element_text(colour=ink,size=11),
    panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
    panel.grid.major.x=element_line(colour="#DDE6ED",linewidth=.35),
    legend.position="top",legend.justification="left",legend.margin=margin(1,0,2,0))

# 1. The left panel uses observed partner and favored rates. A gap
# below zero puts the preferred side on the left of the pair.
positions <- d %>% mutate(group=paste(pattern,arm),center=ticks[match(group,groups)],
   y=center+c(T=.247,M=0,H=-.247)[channel],label_x=hi+.30,label=sprintf("%+.2f",difference),
   favored_label=sprintf("%.1f",preferred),partner_label=sprintf("%.1f",partner),
   high_x=preferred+.53*sign(difference),low_x=partner-.53*sign(difference),
   CBM2_y=y+.08,CBM3_y=y-.08)
levels <- positions %>% filter(channel=="T") %>% mutate(
    label_y=paste0("Normal ",arm,"\n",format(minimum_sites,big.mark=",",trim=TRUE),"–",
                         format(maximum_sites,big.mark=",",trim=TRUE)," CpGs"))
write_precise(positions,file.path(folder,"orientation_positions.tsv"))
stopifnot(all(levels$center==ticks),all(abs(d$preferred-d$partner-d$difference)<1e-8))
lines <- list(geom_hline(yintercept=c(.66,3.15),colour="#D9E2EA",linewidth=.28),
              geom_hline(yintercept=2.02,colour="#BACAD7",linewidth=.48))
left <- ggplot(levels,aes(y=center))+lines+
   geom_segment(aes(x=partner,xend=preferred,yend=center),linewidth=1,colour="#A9BDC9")+
   geom_point(aes(x=partner,fill="Partner"),shape=21,colour="#8091A2",stroke=.9,size=3.6)+
   geom_point(aes(x=preferred,fill="DNMT3A favored"),shape=21,colour=ink,size=3.6)+
   geom_text(aes(x=high_x,label=favored_label,hjust=as.numeric(difference<0)),size=3.4,fontface="bold",colour=ink)+
   geom_text(aes(x=low_x,label=partner_label,hjust=as.numeric(difference>0)),size=3.4,colour="#536A7C")+
   annotate("text",x=31.1,y=c(4.25,1.75),label=paste("Preferences favor",tolower(labels)),hjust=0,
            size=3.75,fontface="bold",colour=ink)+
   scale_fill_manual(NULL,values=c("DNMT3A favored"=ink,Partner="white"),breaks=c("DNMT3A favored","Partner"))+
   scale_x_continuous(breaks=seq(33,48,3))+scale_y_continuous(breaks=ticks,labels=levels$label_y)+
   coord_cartesian(xlim=c(31,49.8),ylim=c(-.62,4.55),expand=FALSE)+
   labs(title="A    Total modification",x="Modified CG among valid calls (%)",y=NULL)+style

# 2. The same total differences appear on the right with their M
# and H contributions. Error bars are paired chromosome omissions.
# The small open points on each total row show the individual mice.
right <- ggplot(positions,aes(x=difference,y=y,colour=channel))+lines+
    geom_vline(xintercept=0,colour="#7B94A7",linewidth=.42)+
    geom_segment(aes(x=0,xend=difference,yend=y),linewidth=2.4,alpha=.2,show.legend=FALSE)+
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.1,linewidth=.6,show.legend=FALSE)+
    geom_point(size=2.25)+
    geom_point(data=levels,aes(CBM2,CBM2_y),shape=21,size=1.65,fill="white",show.legend=FALSE)+
    geom_point(data=levels,aes(CBM3,CBM3_y),shape=21,size=1.65,fill="white",show.legend=FALSE)+
    geom_text(aes(x=label_x,label=label),hjust=0,size=3.3,fontface="bold",show.legend=FALSE)+
    scale_colour_manual(NULL,values=colors,breaks=c("T","M","H"),labels=c("Total","5mCG","5hmCG"))+
    scale_y_continuous(breaks=NULL)+scale_x_continuous(breaks=seq(-4,10,2))+
    coord_cartesian(xlim=c(-4.75,11.9),ylim=c(-.62,4.55),expand=FALSE)+
    labs(title="B    Strand differences",x="Favored minus partner (percentage points)",y=NULL)+style
figure <- (left | right)+plot_layout(widths=c(1,1.21))+plot_annotation(
   title="The preferred strand carries less modified CG in normal losses only when both scores align",
   subtitle="Two eight-week cerebella    •    Separate P12 and adult controls define normal gain and loss    •    DNMT3A and TET preferences orient the comparisons",
   caption=paste("Chromosomes 5–19. Matched on exact sequence and the other mouse’s total and 5hmCG levels in ten-point bins. Ranges span mice and four screens.",
      "Open circles in B show individual mice. Bars give 95% genomic intervals. Strand rates can come from different DNA molecules.",sep="\n"),
   theme=theme(plot.title=element_text(size=15.5,face="bold",colour=ink),
     plot.subtitle=element_text(size=11,colour="#526678",margin=margin(3,0,14,0)),
     plot.caption=element_text(hjust=0,size=9.8,lineheight=1.2,colour="#526678",margin=margin(10,0,0,0)),
     plot.margin=margin(15,18,14,16)))
ggsave(file.path(folder,"orientation.pdf"),figure,width=13.5,height=7.35,device=cairo_pdf)
ggsave(file.path(folder,"orientation.png"),figure,width=13.5,height=7.35,dpi=175)
cat("Saved the two-panel figure and coordinates in",folder,"\n")
