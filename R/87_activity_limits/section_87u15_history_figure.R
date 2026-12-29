# 87_activity_limits/section_87u15_history_figure.R
# Which externally defined group loses less adult acetylation share?
# Unit: a group mean, a single adult library, an interval or an activity fifth.
# Inputs: 87u14 reference.tsv, adult.tsv, classes.tsv and fifths.tsv.
# Outputs: figures/history.pdf, history.png and the two earlier presentation variants.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u15_history_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
folder <- "87_activity_limits/figures"
ref <- read.delim(file.path(folder,"reference.tsv"))
adult <- read.delim(file.path(folder,"adult.tsv"))
classes <- read.delim(file.path(folder,"classes.tsv"))
fifths <- read.delim(file.path(folder,"fifths.tsv"))
teal <- "#006D67"
gold <- "#A65E19"
ink <- "#172E42"
blue <- "#18608A"
red <- "#B7462F"
groups <- c(high=teal,low=gold)
lab <- c(high="Later",low="Earlier")
dates <- sort(unique(adult$date))
theme_profile <- theme_classic(base_size=11)+theme(axis.line=element_line(colour="#768590",linewidth=.35),
  panel.grid.major.y=element_line(colour="#E2E8EB",linewidth=.3),axis.text=element_text(colour=ink),
  axis.title=element_text(colour=ink),plot.title=element_text(colour=ink,face="bold",size=12.5,margin=margin(b=9)),
  panel.grid.major.x=element_blank(),plot.margin=margin(8,14,10,8),legend.position="none")
shape <- scale_shape_manual(values=setNames(c(21,24,22),dates))

# 1. Draw the normal profile first. The earliest layout spaced
# ages equally. The later drawings separate P14 and P20 by six days.
reference_panel <- function(first=FALSE) {
  points <- mutate(ref,x=if (first) first_x else day)
  scale <- if (first) 0:2 else c(10,14,20)
  limits <- if (first) c(-.21,2.65) else c(9.1,23)
  ggplot(points,aes(x,relative,colour=group,shape=group))+
  geom_line(linewidth=1.05)+geom_point(size=2.9)+
  geom_text(data=filter(points,day==20),aes(label=lab[group]),hjust=-.16,fontface="bold",size=3.5,show.legend=FALSE)+
  scale_colour_manual(values=groups)+scale_shape_manual(values=c(high=16,low=15))+
  scale_x_continuous(breaks=scale,labels=c("P10","P14","P20"))+
  coord_cartesian(xlim=limits,ylim=c(.65,1.35),expand=FALSE)+
  labs(title="A    Normal labeled granule cells",x="Age in the Zhao reference",y="H3K27ac / two-group mean")+theme_profile
}
a <- reference_panel()

# 2. Shading spans all five controls' attainable profiles. The
# filled symbols identify the three dates and bars the observed means.
means <- distinct(adult,genotype,center,average)
ceiling <- adult$maximum[1]
b <- ggplot(adult,aes(x,observed))+
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=adult$minimum[1],ymax=ceiling,fill="#E5EFF5")+
  geom_hline(yintercept=ceiling,linetype="dashed",colour=blue)+
  geom_segment(data=means,aes(x=center-.28,xend=center+.28,y=average,yend=average,colour=genotype),
               inherit.aes=FALSE,linewidth=1)+
  geom_point(aes(fill=genotype,shape=date),colour="white",size=3.2,stroke=.6)+
  geom_text(data=means,aes(x=center+.30,y=average,label=sprintf("%+.3f",average),colour=genotype),
            inherit.aes=FALSE,hjust=0,size=3.3,fontface="bold")+
  annotate("text",x=1.55,y=.1,label="Range attainable in\nany one control",hjust=1,size=3.1,colour=blue)+
  scale_colour_manual(values=c(ctrl=blue,mut=red))+scale_fill_manual(values=c(ctrl=blue,mut=red))+shape+
  scale_x_continuous(breaks=0:1,labels=c("Control","Bap1 mutant"))+
  coord_cartesian(xlim=c(-.45,1.65),ylim=c(-.035,.6),expand=FALSE)+
  labs(title="B    Every adult mutant exceeds the limit",x="Adult H3K27ac CUT&RUN",y="H3K27ac log₂(later / earlier)")+theme_profile

# 3. Compare each class separately and show the reversal at the
# weakest sites using the original equal weighting of dates.
c_plot <- ggplot(classes,aes(x,delta,colour=group,shape=group))+
  geom_hline(yintercept=0,colour="#7A8893")+
  geom_errorbar(aes(ymin=lo,ymax=hi),width=.06,linewidth=.8)+geom_point(size=3)+
  geom_text(aes(label=paste(lab[group],sprintf("%+.2f",delta)),hjust=ifelse(group=="high",1.14,-.14)),size=3.1)+
  scale_colour_manual(values=groups)+scale_shape_manual(values=c(high=16,low=15))+
  scale_x_continuous(breaks=0:1,labels=c("H3K27ac","H2AK119ub"))+
  coord_cartesian(xlim=c(-.55,1.55),ylim=c(-.82,.64),expand=FALSE)+
  labs(title="C    Both classes lose acetylation share",x="Same adult 1,001 bp windows",y="Mutant − control (log₂ CPM)")+theme_profile
d <- ggplot(fifths,aes(x,effect))+
  geom_hline(yintercept=0,colour="#7A8893")+
  geom_line(data=distinct(fifths,rank,average),aes(rank,average),colour=teal,linewidth=1)+
  geom_point(aes(shape=date),fill="white",colour=teal,size=2.8,stroke=1)+shape+
  scale_x_continuous(breaks=1:5,labels=c("1  Weak","2","3","4","5  Strong"))+
  coord_cartesian(xlim=c(.65,5.35),ylim=c(-.21,.5),expand=FALSE)+
  labs(title="D    The weakest sites differ in direction",x="Control H3K27ac fifth from other dates",
       y="Mutant − control, log₂(later / earlier)")+theme_profile

# 4. Preserve the early coordinate system and the two later captions
# separately. The current plot is the only recommended reading.
for (version in c("history","history_second","history_first")) {
  first <- version=="history_first"
  name <- "Adult H3K27ac share falls less at sites active later in the granule-cell reference"
  A <- a
  D <- d
  label <- "Largest limit"
  if (first) {
    name <- "Normal granule-cell activation history distinguishes sites that retain more H3K27ac"
    A <- reference_panel(first=TRUE)
    D <- d+labs(title="D    The effect depends on starting activity")
    label <- "Highest allowed"
  } else if (version=="history_second") {
    label <- "Any control ≤"
    D <- d+labs(title="D    The largest differences occur at active sites")
  }
  B <- b+annotate("text",x=-.39,y=ceiling+.035,label=sprintf("%s  %.3f",label,ceiling),
                  hjust=0,colour=blue,size=3.2)
  title <- if (version=="history") name else paste("Earlier layout   ·",name)
  caption <- paste("A   Signals are relative to both groups at each age.   B   Symbols identify adult collections, horizontal lines show means.",
   "C   Collection-adjusted 95% intervals. H3K27ac has 5 libraries per genotype and H2AK119ub has 6.",
   "D   The line weights dates equally. In B and D the circle, triangle and square mark 3 Jan 2024, 12 Aug 2024 and 1 Apr 2025.",sep="\n")
  figure <- (A+B+c_plot+D)+plot_layout(ncol=2)+plot_annotation(title=title,
     subtitle="Mouse cerebellum    /    7,300 later and 7,219 earlier sites    /    The same external groups enter both assays",
     caption=caption,theme=theme(plot.title=element_text(size=15.5,face="bold",colour=ink),
         plot.subtitle=element_text(size=10.6,colour="#415D72",margin=margin(t=5,b=15)),
         plot.caption=element_text(size=9.6,hjust=0,colour="#415D72",lineheight=1.25),
         plot.margin=margin(13,20,15,16)))
  ggsave(file.path(folder,paste0(version,".pdf")),figure,width=12.7,height=8.45,device=cairo_pdf)
  if (version=="history") ggsave(file.path(folder,"history.png"),figure,width=12.7,height=8.45,dpi=165)
  cat(version,"saved in",folder,"\n")
}
