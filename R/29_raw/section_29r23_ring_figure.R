# 29_raw/section_29r23_ring_figure.R
# Do H3K27me3 and RING1B co-occur at active adult summits, and how early is the difference visible?
# Unit    one plotted summit, event group, P12 history or library-level effect estimate
# Inputs  29r22 plotting tables with relative levels and both versions of the axis limits
# Outputs 29_raw/figures/ ring_history.pdf, ring_history.png and earlier axis comparison
# From research/R in mariner_env run
# Rscript 29_raw/section_29r23_ring_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
tables <- "29_raw/tables/history"
out <- "29_raw/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sites <- fread(file.path(tables,"plot_ring_points.tsv.gz"))
limits <- fread(file.path(tables,"plot_ring_limits.tsv"))
categories <- fread(file.path(tables,"plot_ring_history.tsv"))
bars <- fread(file.path(tables,"plot_ring_frequency.tsv"))
changes <- fread(file.path(tables,"plot_ring_strength.tsv"))
ink <- "#17293B"
quiet <- "#475B70"
teal <- "#1B6D80"
berry <- "#82385A"
brown <- "#A45820"
colors <- c("Neither event"="#9CB0BC","RING1B gain"=brown,"New H3K27me3 peak"=teal,"Both events"=berry)
theme_panel <- theme_minimal(base_size=11) +
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),
   axis.title=element_text(size=10),panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#DBE6EC"),
   plot.title.position="plot",plot.title=element_text(face="bold",size=13,margin=margin(b=5)),
   plot.subtitle=element_text(size=10,colour=quiet,margin=margin(b=8)),
   legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=9),
   legend.key.size=grid::unit(.42,"cm"),plot.margin=margin(9,15,12,12))

# 29r23.1  Show both modifications on the complete set of sites ----
# The two axes are H3K27me3 relative to an external reference in
# the indicated genotype. Colour identifies the two peak events.
relative_plot <- function(bounds) {
  d <- copy(sites)
  d[,group:=factor(group,levels=names(colors))]
  setorder(d,group)
  names <- sprintf("%s (%s)",levels(d$group),format(as.integer(table(d$group)),big.mark=",",trim=TRUE))
  ggplot(d,aes(ref_ctrl,ref_mut,colour=group)) +
    annotate("segment",x=.0018,xend=1.1,y=.0018,yend=1.1,linetype="dashed",linewidth=.5,colour=quiet) +
    geom_hline(yintercept=bounds$reference,colour=ink,linetype="dotted",linewidth=.6) +
    annotate("text",x=.00105,y=bounds$reference*1.45,label="10th percentile",hjust=0,size=3,colour=ink) +
    geom_point(aes(size=group,alpha=group),stroke=0) +
    scale_colour_manual(values=colors,labels=names,guide=guide_legend(nrow=2,byrow=TRUE,
              override.aes=list(size=2.6,alpha=1))) +
    scale_size_manual(values=c(.75,1.6,2.1,2.6),guide="none") +
    scale_alpha_manual(values=c(.48,.8,.9,1),guide="none") +
    scale_x_log10(breaks=c(.001,.01,.1,1),labels=c("0.001","0.01","0.1","1")) +
    scale_y_log10(breaks=c(.001,.01,.1,1),labels=c("0.001","0.01","0.1","1")) +
    coord_cartesian(xlim=c(bounds$xmin,bounds$xmax),ylim=c(bounds$ymin,bounds$ymax),expand=FALSE) +
    labs(title="A    Relative H3K27me3 signal in adults",subtitle="Each point represents a 4,001 bp summit window.",
         x="Control / reference median",y="Mutant / reference median") + theme_panel
}
panel_a <- relative_plot(limits[version=="full"])

# 29r23.2  Compare P12 peak coverage with P12 count evidence ----
# Sum over mutually exclusive segments. The first two together
# represent a primary P12 gain under the date-adjusted model.
categories[,definition:=factor(definition,levels=c("all_eight","other_gain","no_gain"))]
panel_b <- ggplot(categories) +
  geom_rect(aes(xmin=left,xmax=right,ymin=y-.29,ymax=y+.29,fill=definition)) +
  geom_text(data=categories[sites>0],aes(label=sites,x=label_x,y=y,colour=definition=="all_eight"),
          size=3.5,fontface="bold") +
  geom_text(data=unique(categories[,.(y,n)]),aes(x=n+.45,y=y,label=paste0("n = ",n)),hjust=0,colour=quiet,size=3) +
  scale_colour_manual(values=c(ink,"white"),guide="none") +
  scale_fill_manual(values=c(teal,"#80BDC0","#E0E9EE"),
     labels=c("Gain in all eight analyses","Other primary gain","No primary gain"),
     guide=guide_legend(nrow=2,byrow=TRUE)) +
  scale_x_continuous(limits=c(0,31),breaks=seq(0,25,5),expand=c(0,0)) +
  scale_y_continuous(limits=c(.45,3.55),breaks=1:3,labels=c("Neither group","Mutant only","Both groups")) +
  labs(title="B    Evidence for a difference at P12",subtitle="Rows show P12 H3K27me3 peak coverage at the 54 acquired sites.",
       x="Adult acquisitions (sites)",y=NULL) + theme_panel + theme(panel.grid.major.y=element_blank())

# 29r23.3  Separate site frequencies from the size of the response ----
# Panel C retains the 54 and 4,698 denominators for all three
# criteria. Panel D uses Welch intervals on the three primary pairs.
bars[,population:=factor(population,levels=c("new","other"))]
panel_c <- ggplot(bars,aes(percent,y)) +
  geom_col(aes(fill=population),orientation="y",width=.21,position="identity") +
  geom_text(aes(x=percent+1.1,label=sprintf("%s/%s",format(events,big.mark=",",trim=TRUE),
         format(n,big.mark=",",trim=TRUE))),colour=ink,hjust=0,size=3.1) +
  scale_fill_manual(values=c(berry,teal),labels=c("New H3K27me3 peak","Other sites")) +
  scale_x_continuous(limits=c(0,94),breaks=seq(0,80,20),labels=function(x)paste0(x,"%"),expand=c(0,0)) +
  scale_y_continuous(limits=c(.5,3.5),breaks=1:3,labels=c("Higher mean","Separated and\nearlier gain","DiffBind gain")) +
  labs(title="C    Frequency of RING1B gains",subtitle="Nineteen acquisitions overlap a significant RING1B gain.",
       x="Sites meeting each response criterion",y=NULL) + theme_panel + theme(panel.grid.major.y=element_blank())
panel_d <- ggplot(changes,aes(estimate,y)) +
  geom_vline(xintercept=0,colour=quiet,linewidth=.5) +
  geom_errorbar(aes(xmin=welch_low,xmax=welch_high,colour=adjustment),orientation="y",width=.12,linewidth=.8) +
  geom_point(aes(colour=adjustment),size=3.4) +
  geom_text(aes(x=1.97,label=sprintf("%+.2f",estimate)),hjust=0,size=3.5,fontface="bold",colour=ink) +
  scale_colour_manual(values=c(unweighted=berry,simple=teal,other_control=brown),guide="none") +
  scale_x_continuous(limits=c(-.25,2.35),breaks=seq(0,2,.5)) +
  scale_y_continuous(limits=c(.5,3.5),breaks=1:3,labels=c("Expanded match","Local match","Unweighted")) +
  labs(title="D    RING1B contrast after matching",subtitle="Estimates and 95% Welch intervals in the primary libraries",
       x="Mutant minus control in log2 RING1B ratio\n(acquired / remaining sites)",y=NULL) +
  theme_panel + theme(panel.grid.major.y=element_blank())
figure <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_annotation(title="Which H3K27me3 acquisitions also gain RING1B?",
   subtitle="All 4,752 H2AK119ub gains begin inside adult control H3K27ac peaks and outside adult control H3K27me3 peaks.",
   caption=paste("The dashed diagonal denotes equal relative signal. The dotted line marks the tenth percentile of reference peaks.",
     "A primary P12 gain uses a date-adjusted count model. Separation requires all three primary RING1B mutants above all three controls.",
     "The earlier RING1B pair supplies a separate direction check and the baseline in the expanded match.",sep="\n"),
   theme=theme(plot.title=element_text(face="bold",size=19,colour=ink),
       plot.subtitle=element_text(size=11.5,colour=quiet,margin=margin(t=5,b=7)),
       plot.caption=element_text(size=9.8,colour=quiet,hjust=0,lineheight=1.25),plot.margin=margin(16,20,13,20)))
ggsave(file.path(out,"ring_history.pdf"),figure,width=13.8,height=10.7,device=cairo_pdf,bg="white")
ggsave(file.path(out,"ring_history.png"),figure,width=13.8,height=10.7,dpi=180,bg="white")
ggsave(file.path(out,"initial_ring_axes.pdf"),relative_plot(limits[version=="initial"]),
       width=6.9,height=5.3,device=cairo_pdf,bg="white")
cat("Saved the acquisition figure and first-version axes under",out,"\n")
