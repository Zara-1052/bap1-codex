# 29_sides/section_29s24_timing_figure.R
# Does the H3K27me3 difference strengthen with age in the same distance band?
# Unit    one sample, band-specific mean contrast or age interaction
# Inputs  29s23 timing_plot and timing_raw tables
# Outputs 29_sides/figures/ timing_plot and timing_raw in PDF and PNG
# From research/R in mariner_env run
# Rscript 29_sides/section_29s24_timing_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
tables <- "29_sides/tables"
out <- "29_sides/figures"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
ink <- "#182F43"
quiet <- "#506375"
blue <- "#126879"
plum <- "#872E59"
brown <- "#9A4E24"
pale <- "#DFE8EB"
age_colours <- c(P12=blue,adult=plum)
roster_colours <- c(complete=ink,nonoverlap=blue,within_gene=brown)
roster_labels <- c("All complete sites","Nonoverlapping","Inside one gene")
zone <- c("1–2","3–10","11–50")
labels <- c(plot="Normalized CUT&RUN tracks",raw="Mapped CUT&RUN fragments at MAPQ ≥30")
style <- theme_minimal(base_size=11) +
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),axis.title=element_text(size=10),
        plot.title=element_text(size=13,face="bold",margin=margin(b=4)),
        plot.subtitle=element_text(size=10,colour=quiet,margin=margin(b=10)),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(colour=pale,linewidth=.35),
        plot.margin=margin(10,17,9,15),plot.title.position="plot",legend.title=element_blank(),
        legend.position="bottom",legend.text=element_text(size=9),legend.spacing.x=grid::unit(.3,"cm"))
for (kind in names(labels)) {
  prefix <- file.path(tables,paste0("timing_",kind,"_"))
  libraries <- fread(paste0(prefix,"libraries.tsv"))
  changes <- fread(paste0(prefix,"changes.tsv"))
  heat <- fread(paste0(prefix,"heat.tsv"),colClasses=list(character="label"))
  by_age <- fread(paste0(prefix,"effects.tsv"))
  intervals <- fread(paste0(prefix,"interactions.tsv"))

  # 29s24.1  Follow each pair from control to mutant ----
  # A lower ratio means less H3K27me3 at the high-K36-change sites
  # relative to the low-change sites in that library.
  limits <- c(min(-1.34,min(libraries$contrast)-.12),max(.94,max(libraries$contrast)+.33))
  samples <- ggplot(libraries,aes(x,contrast,colour=stage)) +
    geom_hline(yintercept=0,colour=quiet,linewidth=.35) +
    geom_line(aes(group=interaction(stage,rep)),linewidth=.65,alpha=.65) +
    geom_point(aes(fill=ifelse(condition=="ctrl","white",age_colours[stage])),
               shape=21,stroke=1.05,size=3) +
    geom_text(data=changes,aes(y=limits[2]-.04*diff(limits),label=sprintf("Δ %+.2f",y)),
              fontface="bold",size=3.6,vjust=1) +
    scale_colour_manual(values=age_colours,guide="none") + scale_fill_identity() +
    scale_x_continuous(limits=c(-.38,3.82),breaks=c(0,1,2.45,3.45),
       labels=c("P12\ncontrol","P12\nmutant","Adult\ncontrol","Adult\nmutant"),expand=c(0,0)) +
    coord_cartesian(ylim=limits,expand=FALSE) +
    labs(title="A     Separation between sites increases in adults",
      subtitle="Each point represents a library across 4,752 eligible active gains.",
      x=NULL,y="H3K27me3 log2(high / low)") +
    style + theme(panel.grid.major.x=element_blank())

  # 29s24.2  Compare the matched distances with their neighbors ----
  bound <- unique(heat$bound)
  stopifnot(length(bound)==1L)
  matrix <- ggplot(heat,aes(x,y)) +
    geom_tile(aes(fill=adult),colour="white",linewidth=1) +
    geom_tile(data=heat[same==TRUE],fill=NA,colour=ink,linewidth=.7,width=.975,height=.975) +
    geom_text(aes(label=label,colour=light,fontface=ifelse(same,"bold","plain")),size=4.8) +
    scale_fill_gradient2(low=blue,mid="#F7FAFC",high="#E9B897",limits=c(-bound,bound),guide="none") +
    scale_colour_manual(values=c("TRUE"="white","FALSE"=ink),guide="none") +
    scale_x_continuous(breaks=1:3,labels=zone,expand=c(0,0)) +
    scale_y_continuous(breaks=1:3,labels=rev(zone),expand=c(0,0)) +
    labs(title="B     The strongest adult response is local",
         subtitle="Mutant minus control in the log2 ratio of the two flanks.",
         x="H3K27me3 measurement band (kb)",y="H3K36me2 selection band (kb)") +
    style + theme(panel.grid=element_blank())

  # 29s24.3  Keep age-specific estimates and their difference separate ----
  stopifnot(all(by_age$low<=by_age$effect & by_age$effect<=by_age$high))
  effects <- ggplot(by_age,aes(x,effect,colour=stage)) +
    geom_hline(yintercept=0,colour=quiet,linewidth=.35) +
    geom_vline(xintercept=.5,colour=quiet,linetype="dashed",linewidth=.4) +
    geom_errorbar(aes(ymin=low,ymax=high),width=.11,linewidth=.65) +
    geom_point(size=3,shape=21,aes(fill=stage),colour="white",stroke=.4) +
    scale_colour_manual(values=c(early=blue,adult=plum),limits=c("early","adult"),labels=c("P12","Adult")) +
    scale_fill_manual(values=c(early=blue,adult=plum),guide="none") +
    scale_x_continuous(limits=c(-.58,3.58),breaks=0:3,labels=c("Different\nsites",paste(zone,"kb")),expand=c(0,0)) +
    coord_cartesian(ylim=c(min(-1.48,min(by_age$low[by_age$stage=="adult"])-.09),.17),expand=FALSE) +
    labs(title="C     H3K27me3 change at each age",
       subtitle="Different summits at left and paired sides at matched distances.",
       x=NULL,y="Mutant − control in log2 ratio") +
    style + theme(panel.grid.major.x=element_blank())
  sensitivity <- ggplot(intervals,aes(interaction,y,colour=scope,shape=scope)) +
    geom_vline(xintercept=0,colour=quiet,linewidth=.35) +
    geom_errorbar(aes(xmin=low,xmax=high),orientation="y",width=.09,linewidth=.55) +
    geom_point(size=2.8) +
    scale_colour_manual(values=roster_colours,limits=names(roster_colours),labels=roster_labels) +
    scale_shape_manual(values=c(16,15,18),limits=names(roster_colours),labels=roster_labels) +
    scale_y_continuous(limits=c(-.5,2.42),breaks=0:2,labels=paste(rev(zone),"kb"),expand=c(0,0)) +
    coord_cartesian(xlim=c(min(-.6,min(intervals$low)-.03),max(.07,max(intervals$high)+.03)),expand=FALSE) +
    labs(title="D     Difference between ages after reselection",
       subtitle="Each population uses its own quartiles and orientation weights.",
       x="Adult − P12 in genotype effects (log2 units)",y=NULL) +
    style + theme(panel.grid.major.y=element_blank())

  caption <- paste("High and low refer to adult H3K36me2 change. Each split selects 1,110 of 4,437 complete sites for flank comparisons.",
      "The fits balance H2AK119ub and H3K27ac. Lines join nominal pairs. Bars give conditional 95% intervals across four pairs per age.",
      "P12 and adult measurements come from different animals. Distances count 1 kb tiles from the summit tile.",sep="\n")
  figure <- (samples + matrix) / (effects + sensitivity) +
    plot_annotation(title="The flank with the larger H3K36me2 change gains less H3K27me3",
       subtitle=paste(labels[[kind]],"in Math1-Cre cerebellum"),caption=caption,
       theme=theme(plot.title=element_text(size=19,face="bold",colour=ink),
           plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(hjust=0,size=10,colour=quiet),
           plot.margin=margin(15,20,14,20)))
  name <- file.path(out,paste0("timing_",kind))
  ggsave(paste0(name,".pdf"),figure,device=cairo_pdf,width=13.5,height=10.4,bg="white")
  ggsave(paste0(name,".png"),figure,width=13.5,height=10.4,dpi=160,bg="white")
  cat("Saved",name,"in PDF and PNG\n")
}
