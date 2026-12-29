# 84_spatial_recount/section_84m_position_figure.R
# Does the adult DNA response at the center describe the whole neighborhood?
# Unit: an adult mutant minus control difference or a difference of changes.
# Inputs: 84l position.tsv, position_support.tsv and ub_changes.tsv.
# Outputs: 84_spatial_recount/figures/{points,brief}.tsv and
#          position.{pdf,svg,png}, brief_position.pdf
# Working directory: research/R
# Rscript 84_spatial_recount/section_84m_position_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
figures <- "84_spatial_recount/figures"
d <- read.delim(file.path(figures,"position.tsv"))
support <- read.delim(file.path(figures,"position_support.tsv"))
ub <- read.delim(file.path(figures,"ub_changes.tsv"))
pools <- c("F1","F2","M1","M2")
zones <- c("core","mid","outer")
region_labels <- c("Center\n±250 bp","Flanks\n1–2 kb","Outer DNA\n3–12.5 kb")
ink <- "#132F46"
muted <- "#445F74"
palette <- c(KR="#70469D",Ac="#087962",U_vs_neither="#155C95",A_vs_neither="#087962")
arm_name <- c(KR="H3K4me3 and RING1B rise",Ac="H3K27ac falls",
              U_vs_neither="H2AK119ub rises",A_vs_neither="H3K27ac falls")
signed <- function(x) sub("-","−",sprintf("%+.2f",x),fixed=TRUE)
format_n <- function(x) format(x,big.mark=",",trim=TRUE)

# 1. A solid marker gives the study mean and four small open points
# give the sex-by-batch differences. Keep the original horizontal
# offsets so the paired measurements can be followed from the table.
id <- match(d$zone,zones)-1L
d$top <- d$comparison %in% c("Ac","A_vs_neither")
d$x <- id+ifelse(d$top,.186,-.186)
d$marker <- ifelse(d$top,"s","o")
d$color <- unname(palette[d$comparison])
d$text <- signed(d$effect)
d$tip <- ifelse(d$top,pmax(d$hi,apply(d[pools],1,max)),pmin(d$lo,apply(d[pools],1,min)))
stopifnot(max(abs(rowMeans(d[pools])-d$effect))<1e-6)
points <- bind_rows(lapply(seq_along(pools),function(i) {
  dx <- c(-.097,-.051,.051,.097)[i]
  d %>% select(comparison,zone,x,effect,lo,hi,color,marker,top,text,tip) %>%
    mutate(pool=pools[i],pool_x=x+dx,pool_y=d[[pools[i]]])
}))
print(filter(points,comparison=="KR",zone=="core"))
write_precise(points,file.path(figures,"points.tsv"))

# 2. Display the two populations on separate scales. Panel A is
# the effect within a group. Panel B subtracts the matched neither
# estimate before showing the additional effect.
panel_plot <- function(code,heading,subheading,units,limits,ticks) {
  a <- d[d$panel==code, ]
  names <- unique(a$comparison)
  p <- points[points$comparison %in% names, ]
  stopifnot(min(a$lo,p$pool_y)>limits[1],max(a$hi,p$pool_y)<limits[2])
  ggplot(a,aes(x,effect,colour=comparison))+
    geom_hline(yintercept=0,colour="#7792A3",linewidth=.45)+
    geom_errorbar(aes(ymin=lo,ymax=hi),width=.075,linewidth=.58,show.legend=FALSE)+
    geom_point(data=p,aes(pool_x,pool_y),shape=21,size=1.75,fill="white",stroke=.5,show.legend=FALSE)+
    geom_point(aes(shape=comparison,fill=comparison),size=3.1,stroke=.38,colour="white")+
    geom_label(aes(y=tip,label=text,vjust=ifelse(top,-.25,1.25)),size=3.4,fontface="bold",
               fill="white",linewidth=0,label.padding=grid::unit(.08,"lines"),show.legend=FALSE)+
    scale_colour_manual(values=palette,guide="none")+
    scale_shape_manual(values=setNames(c(21,22),names),breaks=names,labels=arm_name[names])+
    scale_fill_manual(values=palette,breaks=names,labels=arm_name[names])+
    scale_x_continuous(breaks=0:2,labels=region_labels)+
    scale_y_continuous(breaks=ticks)+
    coord_cartesian(xlim=c(-.5,2.5),ylim=limits,expand=FALSE,clip="off")+
    labs(x=NULL,y=units,fill=NULL,shape=NULL,title=heading,subtitle=subheading)+
    theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
      panel.grid.major.y=element_line(colour="#D3DFE5",linewidth=.4),
      plot.title=element_text(face="bold",colour=ink,size=13.2),
      plot.subtitle=element_text(colour=muted,size=10.5,margin=margin(t=3,b=4)),
      legend.position="top",legend.justification="left",legend.margin=margin(1,0,9,0),
      legend.text=element_text(colour=ink,face="bold",size=10.4),
      axis.text=element_text(colour=muted,size=10.8),axis.title=element_text(colour=ink,size=10.5),
      axis.line.x=element_line(colour="#7792A3",linewidth=.42),
      plot.margin=margin(6,17,8,8))
}
gains <- mean(ub$assignment_mean)
A <- panel_plot("A","A    Sites that normally gain modification",
           sprintf("Both groups gain about %.2f log₂ units of H2AK119ub.",gains),
           "Modified CG change (points)",c(-11.7,11.7),seq(-10,10,5))
B <- panel_plot("B","B    Sites active in adult controls",
           "Extra change relative to small measured changes in both marks.",
           "Additional change (points)",c(-3.35,6.55),seq(-2,6,2))
n <- setNames(support$distinct,support$group)
notes <- paste(
  sprintf("A    Matched windows that gain modification during development. Across assignments, %s KR and %s Ac centers contribute.",format_n(n["KR"]),format_n(n["Ac"])),
  sprintf("B    Of %s covered peaks, %s meet the adult count requirement. Each contrast uses a matched control profile.",format_n(n["all_covered"]),format_n(n["after_depth"])),
  "Open circles show the four sex-by-batch pool differences. Bars show nominal 95% intervals from omitting chromosomes.",sep="\n")
figure <- A+B+plot_annotation(
   title="Similar H2AK119ub gains can accompany opposite DNA changes",
   subtitle="Adult Bap1 mutant minus control in percentage points of total modified CG. The two panels use different sites.",
   caption=notes,theme=theme(plot.title=element_text(size=18.4,face="bold",colour=ink),
      plot.subtitle=element_text(colour=muted,size=11.7,margin=margin(t=5,b=17)),
      plot.caption=element_text(colour=muted,hjust=0,size=10.5,lineheight=1.35,margin=margin(t=18)),
      plot.margin=margin(17,22,16,22)))
ggsave(file.path(figures,"position.pdf"),figure,width=12.5,height=7.2,device=cairo_pdf)
ggsave(file.path(figures,"position.svg"),figure,width=12.5,height=7.2,device=grDevices::svg)
ggsave(file.path(figures,"position.png"),figure,width=12.5,height=7.2,dpi=192)

# 3. Page two of the lab brief uses only A. It puts zero at x=352
# points on the printed page and uses 20 page points per percentage
# point. Keep the six bar endpoints and labels for that version too.
brief <- d %>% filter(panel=="A") %>%
    mutate(y=546+35*(match(zone,zones)-1L)+ifelse(comparison=="KR",-6,6),
           center=352+20*effect,lower=352+20*lo,upper=352+20*hi) %>% arrange(y)
write_precise(brief,file.path(figures,"brief.tsv"))
compact <- ggplot(brief,aes(effect,y,colour=comparison))+
  geom_vline(xintercept=0,colour=muted,linewidth=.45)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.8)+
  geom_point(size=2.8)+geom_text(aes(x=hi+.36,label=text),hjust=0,size=3.6,fontface="bold",show.legend=FALSE)+
  scale_y_reverse(breaks=c(546,581,616),labels=c("Center, 500 bp","1–2 kb out","3–12.5 kb out"))+
  scale_colour_manual(values=c(KR="#8C2E5E",Ac="#056657"),breaks=c("KR","Ac"),labels=arm_name[c("KR","Ac")])+
  scale_x_continuous(breaks=seq(-10,10,5),limits=c(-10,10))+
  labs(x="Adult change in total modified CG (percentage points)",y=NULL,colour=NULL,
       title="Two outcomes despite similar H2AK119ub gain",
       caption="Bars show 95% chromosome intervals. Both groups were selected on measured changes.")+
  theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
    plot.title=element_text(colour=ink,face="bold"),plot.caption=element_text(colour=muted,hjust=0),
    axis.text=element_text(colour=ink),legend.position="top",plot.margin=margin(14,22,13,16))
ggsave(file.path(figures,"brief_position.pdf"),compact,width=8.3,height=3.8,device=cairo_pdf)
cat(nrow(d),"estimates and",nrow(points),"pool differences saved in",figures,"\n")
