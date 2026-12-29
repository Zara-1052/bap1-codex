# 79_same_sites/section_79j_same_sites_figure.R
# Do changes in the average and in strand preference have to agree?
# Unit: one arm, measurement and adult pair of pools using the same sampled CpGs.
# Inputs: 79g assignment outcomes, summary estimates and chromosome intervals.
# Outputs: 79_same_sites/figures/{figure_data,groups,points,intervals}.tsv,
# same_sites.pdf, same_sites.png and first_layout.pdf
# Working directory: research/R
# Rscript 79_same_sites/section_79j_same_sites_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "79_same_sites/tables"
figures <- "79_same_sites/figures"
dir.create(figures,showWarnings=FALSE)
pairs <- c("M1","M2","F1","F2")
colour <- c(KR="#70469d",Ac="#087962")
ink <- "#162e42"
light <- "#475f77"
rows <- c(8,7,6,5,2.8,1.8,.8,-.2)
assays <- c(T="Total   ·   evoC",EM="Total   ·   EM-seq",M="5mCG   ·   evoC",H="5hmCG   ·   evoC")
title <- "Bap1 loss weakens strand bias even where modified CG rises"
outcomes <- read.delim(file.path(tables,"transfer.tsv"))
observed <- read.delim(file.path(tables,"assignments.tsv"))
summary <- filter(outcomes,mode=="core",label=="all",arm %in% names(colour))
screens <- filter(observed,mode=="core",label=="all")

# 1. Each point is an average over two appearances of the same adult
# pair. Check the first male pair, then reconstruct all four separately.
one <- filter(screens,arm=="KR",pair=="M1")
print(select(one,screen,pair,sites,windows,mass,T_d_mean,T_d_slope))
print(colMeans(one[c("T_d_mean","T_d_slope")]))
groups <- screens %>% group_by(arm) %>% summarise(min_sites=min(sites),max_sites=max(sites),
    min_windows=min(windows),max_windows=max(windows),adult_control=mean(T_ctrl_mean),.groups="drop") %>%
    mutate(y=if_else(arm=="KR",9.05,3.85),
         name=if_else(arm=="KR","Higher H3K4me3 and RING1B","Lower H3K27ac"))
print(groups)
write_precise(groups,file.path(figures,"groups.tsv"))

# 2. Keep means in percentage points and slopes per single-orientation
# score SD. The first layout overlaid the two sexes vertically. Its
# different offsets are saved separately from the current plot geometry.
data <- dots <- intervals <- list()
for (id in names(colour)) {
  q <- screens[screens$arm==id, ]
  stopifnot(nrow(q)==8L,all(table(q$pair)==2L))
  for (assay in names(assays)) for (measure in c("mean","slope")) {
    name <- paste(assay,"d",measure,sep="_")
    row <- summary[summary$arm==id & summary$item==name, ]
    y <- rows[4L*(match(id,names(colour))-1L)+match(assay,names(assays))]
    per <- tapply(q[[name]],q$pair,mean)[pairs]
    stopifnot(nrow(row)==1L,max(abs(per-unlist(row[pairs])))<1e-9,abs(mean(per)-row$value)<1e-9)
    key <- paste(id,name)
    data[[key]] <- row
    for (version in c("first","final")) {
      offset <- if (version=="first") .14+((0:3)%%2)*.12 else .025+(0:3)*.146
      estimate_y <- if (version=="first") y-.1 else y-.225
      mark <- paste(version,key)
      meta <- data.frame(version,panel=measure,arm=id,assay=assay)
      dots[[mark]] <- data.frame(meta,pair=pairs,sex=substr(pairs,1L,1L),x=as.numeric(per),y=y+offset)
      intervals[[mark]] <- data.frame(meta,value=row$value,lo=row$lo,hi=row$hi,y=estimate_y,row_y=y,
                              text=sub("-","−",sprintf("%+.2f",row$value),fixed=TRUE))
    }
  }
}
write_precise(bind_rows(data),file.path(figures,"figure_data.tsv"))
write_precise(bind_rows(dots),file.path(figures,"points.tsv"))
write_precise(bind_rows(intervals),file.path(figures,"intervals.tsv"))
points <- read.delim(file.path(figures,"points.tsv"))
estimates <- read.delim(file.path(figures,"intervals.tsv"),colClasses=c(text="character"))
groups <- read.delim(file.path(figures,"groups.tsv"))

# 3. The chromosome intervals are different from the four independent
# adult contrasts. Give each one a separate symbol and retain the zero line.
fmt <- function(x) format(x,big.mark=",",trim=TRUE)
range_text <- function(a,b) paste0(fmt(a),"–",fmt(b))
bounds <- c(-.8,9.7)
base <- theme_minimal(base_size=11)+theme(
   plot.title=element_text(size=12.3,colour=ink,face="bold",margin=margin(b=7)),
   plot.subtitle=element_text(size=10,colour=light,margin=margin(b=14)),
   panel.grid=element_blank(),axis.text.y=element_blank(),axis.text.x=element_text(colour=ink),
   axis.title=element_blank(),legend.position="none")
labels <- data.frame(y=rows,label=rep(assays,2),bold=rep(c("bold","bold","plain","plain"),2))
left <- ggplot()+geom_text(data=groups,aes(0,y,label=name,colour=arm),hjust=0,size=3.65,fontface="bold")+
   geom_text(data=labels,aes(.05,y,label=label,fontface=bold),hjust=0,size=3.55,colour=ink)+
   scale_colour_manual(values=colour)+scale_x_continuous(breaks=NULL)+
   coord_cartesian(xlim=c(0,1),ylim=bounds,expand=FALSE,clip="off")+
   labs(title="Chromatin group",subtitle=" ")+base+theme(plot.margin=margin(6,9,6,5))
measure_panel <- function(kind,version) {
  p <- points[points$panel==kind & points$version==version, ]
  e <- estimates[estimates$panel==kind & estimates$version==version, ]
  if (kind=="mean") {
    heading <- "A    Change in mean modification"
    unit <- "Percentage points"
    limits <- c(-12,9)
    ticks <- c(-10,-5,0,5)
    notes <- with(groups,paste(range_text(min_sites,max_sites),"CpGs in",range_text(min_windows,max_windows),"windows"))
  } else {
    heading <- "B    Change in strand bias"
    unit <- "Percentage points per sequence score SD"
    limits <- c(-2.8,1.4)
    ticks <- -2:1
    notes <- sprintf(if (version=="first") "Control mean   %.1f%% modified CG" else
                       "Adult control total (evoC)   %.1f%%",groups$adult_control)
  }
  stopifnot(min(e$lo,p$x)>limits[1],max(e$hi,p$x)<limits[2])
  note <- data.frame(groups,x=mean(limits),label=notes)
  ggplot()+
    geom_vline(xintercept=0,colour="#66798b",linewidth=.5)+
    geom_segment(data=e,aes(x=lo,xend=hi,y=y,yend=y,colour=arm),linewidth=1.12)+
    geom_point(data=e,aes(value,y,fill=arm),shape=21,colour="white",stroke=.4,size=2.9)+
    geom_point(data=p,aes(x,y,shape=sex,colour=arm),fill="white",stroke=.65,
               size=if (version=="first") 1.85 else 1.55)+
    geom_text(data=e,aes(x=Inf,y=row_y,label=text,colour=arm),hjust=-.55,size=3.75,fontface="bold")+
    geom_label(data=note,aes(x,y,label=label,colour=arm),linewidth=0,size=3.35,fill="white",
               label.padding=grid::unit(.09,"lines"))+
    scale_shape_manual(values=c(M=21,F=22))+scale_colour_manual(values=colour)+scale_fill_manual(values=colour)+
    scale_x_continuous(breaks=ticks)+coord_cartesian(xlim=limits,ylim=bounds,expand=FALSE,clip="off")+
    labs(title=heading,subtitle=unit)+base+theme(panel.grid.major.x=element_line(colour="#e1e9ee",linewidth=.38),
       axis.line.x=element_line(colour="#95a6b4",linewidth=.45),plot.margin=margin(6,67,6,9))
}
for (version in c("first","final")) {
  A <- measure_panel("mean",version)
  B <- measure_panel("slope",version)
  notes <- paste(
   "A    Both strands contribute equally. Each group gains ≥20 points of modified CG during development in separate control pools.",
   "B    The slope relates the strand difference to a difference in DNMT3A sequence preference. A decrease indicates weaker alignment.",
   "Solid dots show means with 95% chromosome intervals. Open symbols show four adult pool comparisons (male circles, female squares).",
   "Both assays use the same 24 adults in three-mouse pools. The measurements cannot identify a single DNA duplex.",sep="\n")
  graphic <- left+A+B+plot_layout(widths=c(.72,1,1))+
    plot_annotation(title=title,subtitle="Adult mutant minus control in mouse cerebellum. Both assays measure the same CpGs in each comparison.",
       caption=notes,theme=theme(plot.title=element_text(colour=ink,size=19,face="bold"),
        plot.subtitle=element_text(colour=light,size=11.5,margin=margin(t=5,b=18)),
        plot.caption=element_text(hjust=0,colour=light,size=10.4,lineheight=1.32,margin=margin(t=16)),
        plot.margin=margin(17,22,17,24)))
  name <- if (version=="first") "first_layout" else "same_sites"
  ggsave(file.path(figures,paste0(name,".pdf")),graphic,width=13.1,height=8.6,device=cairo_pdf)
  if (version=="final") ggsave(file.path(figures,"same_sites.png"),graphic,width=13.1,height=8.6,dpi=160)
  cat("Saved",name,"with 16 estimates and 64 pool values in",figures,"\n")
}
