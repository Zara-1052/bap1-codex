# 65_histones/contrast_display.R
# Two measurement denominators and a horizontal interval on each row.
# Sections 65v and 65z5 supply the labels, counts, effects and actual units.
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
data.table::setDTthreads(1L)
ink <- "#163347"
colors <- c("0"="#157475","1"="#AE4A2C")
headings <- theme(plot.title=element_text(face="bold",size=17,colour=ink),
   plot.subtitle=element_text(size=11,colour=ink),plot.caption=element_text(size=10,hjust=0,colour=ink),
   plot.margin=margin(14,20,14,16))
formatted <- function(n) format(n,big.mark=",",scientific=FALSE,trim=TRUE)

# A row compares a/b with c/d. Place the four-column table to
# the left of a quantitative interval plot with one common axis.
show_comparison <- function(rows,title,heads,limits,ticks=seq(limits[1],limits[2],length.out=5L)) {
  stopifnot(all(rows$low<=rows$estimate & rows$estimate<=rows$high),
            all(rows$low>=limits[1]),all(rows$high<=limits[2]))
  n <- nrow(rows)
  rows$y <- rev(seq_len(n))
  rows$first <- paste(formatted(rows$a),formatted(rows$b),sep=" / ")
  rows$second <- paste(formatted(rows$c),formatted(rows$d),sep=" / ")
  rows$text <- sprintf("%+.2f",rows$estimate)
  span <- diff(limits)
  label <- limits[1]-2.52*span
  first <- limits[1]-.96*span
  second <- limits[1]-.38*span
  estimate <- limits[2]+.28*span
  ggplot(rows,aes(y=y,colour=factor(group)))+
    annotate("segment",x=0,xend=0,y=.5,yend=n+.45,colour="#87969B",linewidth=.4)+
    annotate("segment",x=label,xend=estimate+.14*span,y=n/2+.5,yend=n/2+.5,
             colour="#C1CBD0",linewidth=.4)+
    annotate("text",x=label,y=n+1,label=heads[1],hjust=0,size=3.5,fontface="bold",colour=ink)+
    annotate("text",x=c(first,second,mean(limits),estimate),y=n+1,label=heads[2:5],
             size=3.5,fontface="bold",colour=ink)+
    geom_text(aes(label=label),x=label,hjust=0,size=3.55)+
    geom_text(aes(label=first),x=first,colour=ink,size=3.4)+
    geom_text(aes(label=second),x=second,colour=ink,size=3.4)+
    geom_text(aes(label=text),x=estimate,size=3.6,fontface="bold")+
    geom_segment(aes(x=low,xend=high,yend=y),linewidth=.9)+
    geom_point(aes(x=estimate),size=2.8)+
    scale_colour_manual(values=colors,guide="none")+
    scale_y_continuous(limits=c(.45,n+1.55),expand=c(0,0))+
    scale_x_continuous(limits=c(label-.025*span,estimate+.2*span),expand=c(0,0),breaks=ticks)+
    labs(x=NULL,y=NULL,title=title)+theme_minimal(base_size=11)+
    theme(panel.grid=element_blank(),axis.text.y=element_blank(),axis.text.x=element_text(colour=ink),
          plot.title=element_text(face="bold",size=12.5,colour=ink),plot.margin=margin(6,8,6,6))
}
