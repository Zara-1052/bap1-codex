# 56_direction/section_56t_normal_figure.R
# How does the favored strand change between regions of normal gain and loss?
# Unit: a mouse, a granule-cell source group or a contrast over two source halves.
# Inputs: 56j matched mouse gaps, 56p granule data and 56r within-word estimates.
# Outputs: 56_direction/figures/orientation.pdf and .png with three figure_*.tsv
# tables and the point and label coordinates for each panel.
# Working directory: research/R
# Rscript 56_direction/section_56t_normal_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
folder <- "56_direction/figures"
dir.create(folder,showWarnings=FALSE)
read_result <- function(name) data.table::fread(file.path("56_direction/tables",paste0(name,".tsv.gz")),
                                              data.table=FALSE,nThread=1L)
ordered_ages <- c("7w","8w","79w")
color <- c(gain="#136F6A",loss="#824E93")
ink <- "#1B293A"

# 1. In the two measured groups, orient both toward DNMT3A and
# compare sites with aligned and opposed oxidation preferences.
# The other mouse in the same study supplied the matching levels.
mice <- bind_rows(read_result("strand_WGBS"),read_result("strand_nano")) %>%
   filter(metric=="gap",procedure=="other10",class_name %in% c("both","opposed"),
          arm %in% names(color))
stopifnot(nrow(mice)==24,!any(mice$scarce),all(table(mice$class_name,mice$age,mice$arm)==2))
write_precise(mice,file.path(folder,"figure_normal_mice.tsv"))
points <- mice %>% group_by(age,class_name,arm) %>% arrange(animal,.by_group=TRUE) %>%
  mutate(center=match(age,ordered_ages)-1+if_else(arm=="gain",-.16,.16),
         x=center+c(-.047,.047)) %>% ungroup()
labels <- points %>% group_by(age,class_name,arm,center) %>%
  summarise(value=mean(value),y=if (value>=0) max(hi)+.55 else min(lo)-.47,.groups="drop") %>%
  mutate(label=sub("-","−",sprintf("%+.1f",value),fixed=TRUE))
print(labels)
write_precise(points,file.path(folder,"mouse_positions.tsv"))
write_precise(labels,file.path(folder,"mouse_averages.tsv"))
look <- theme_minimal(base_size=11.6)+theme(panel.grid.minor=element_blank(),
     panel.grid.major=element_line(colour="#DCE4EB",linewidth=.33),axis.text=element_text(colour=ink),
     axis.title=element_text(colour=ink),plot.title=element_text(size=12.7,face="bold",colour=ink),
     legend.position="inside",legend.justification=c(1,1),legend.position.inside=c(.99,1),
     legend.direction="horizontal",legend.text=element_text(size=9),legend.margin=margin(0,0,0,0),
     plot.margin=margin(12,8,10,10))
zero <- geom_hline(yintercept=0,linetype=2,linewidth=.35,colour="#566879")
group_scale <- scale_colour_manual(NULL,values=color,breaks=names(color),labels=c("Normal gain","Normal loss"))
assay <- function(case,title) {
  d <- filter(points,class_name==case)
  a <- filter(labels,class_name==case)
  ggplot(d,aes(x,value,colour=arm))+zero+
     geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.5,show.legend=FALSE)+
     geom_point(size=2.2)+geom_text(data=a,aes(x=center,y=y,label=label,vjust=as.integer(value<0)),
             size=3.35,fontface="bold",show.legend=FALSE)+group_scale+
     scale_x_continuous(breaks=0:2,labels=c("7 weeks\nWGBS","8 weeks\nNanopore","79 weeks\nWGBS"))+
     scale_y_continuous(breaks=seq(-4,16,4))+coord_cartesian(xlim=c(-.53,2.53),ylim=c(-5.65,16.6),expand=FALSE)+
     labs(title=title,x=NULL,y="Favored − opposite strand (points)")+look+theme(panel.grid.major.x=element_blank())
}
A <- assay("both","A    DNMT3A and TET favor the same strand")
B <- assay("opposed","B    DNMT3A and TET favor opposite strands")

# 2. For C each vertical line is one source group. Several dissections
# can come from one animal. Compare positions measured in the same nucleus.
sources <- read_result("atlas_orientation") %>%
  filter(mode=="same_nucleus",category=="Granule",grepl("_",source),class_name=="both",quantity=="gap")
stopifnot(nrow(sources)==42,n_distinct(sources$source)==14)
write_precise(sources,file.path(folder,"figure_source_groups.tsv"))
cells <- sources %>% filter(arm %in% names(color)) %>% mutate(
  x=match(source,sort(unique(source),method="radix"))-1L,area=sub("_.*$","",source))
lines <- cells %>% select(x,area,arm,value) %>% tidyr::pivot_wider(names_from=arm,values_from=value)
stopifnot(all(lines$gain>lines$loss))
labels_c <- lines %>% group_by(area) %>% summarise(at=mean(x),start=min(x)-.5,.groups="drop")
write_precise(cells,file.path(folder,"nucleus_positions.tsv"))
C <- ggplot()+geom_vline(xintercept=labels_c$start[-1],colour="#DCE4EB",linewidth=.35)+zero+
     geom_segment(data=lines,aes(x=x,xend=x,y=gain,yend=loss),colour="#AEBFCB",linewidth=.58)+
     geom_point(data=cells,aes(x,value,colour=arm),size=2.3)+group_scale+
     scale_x_continuous(breaks=labels_c$at,labels=labels_c$area)+scale_y_continuous(breaks=seq(-8,16,4))+
     coord_cartesian(ylim=c(-10.5,17),expand=FALSE,xlim=c(-.65,13.65))+
     labs(title="C    Within granule nuclei, aligned preferences",y="Favored − opposite strand (points)",
          x="Dissection   •   14 source groups, 96 nuclei")+look+
     theme(panel.grid.major.x=element_blank(),legend.justification=c(0,1),legend.position.inside=c(0,1))

# 3. The last panel compares the direction of discordant draws after
# a within-word adjustment. It uses both cross-sample orders.
settings <- data.frame(series=c("WGBS","nano","granule","WGBS"),rule=c("7w","T","same_cell","79w"),
           display=c("7 weeks • WGBS","8 weeks • nanopore","Granule nuclei","79 weeks • WGBS"))
odds <- bind_rows(lapply(unique(settings$series),function(k) read_result(paste0("discordant_",k)))) %>%
  filter(metric=="by_exposure",class_name %in% c("both","shift"),animal=="cross") %>%
  inner_join(settings,by=c("series","rule"),relationship="many-to-one")
stopifnot(nrow(odds)==8L)
write_precise(odds,file.path(folder,"figure_discordance.tsv"))
odds <- odds %>% mutate(y=match(display,settings$display)-1+if_else(class_name=="both",.12,-.12),
                      label=sprintf("%.2f",value))
write_precise(odds,file.path(folder,"discordance_positions.tsv"))
D <- ggplot(odds,aes(value,y,colour=class_name))+
   geom_vline(xintercept=0,linetype=2,colour="#566879",linewidth=.35)+
   geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.65,show.legend=FALSE)+geom_point(size=2.25)+
   geom_text(data=filter(odds,class_name=="both"),aes(x=hi+.04,label=label),hjust=0,size=3.3,show.legend=FALSE)+
   scale_colour_manual(NULL,values=c(both=ink,shift="#929FAF"),labels=c("Aligned preferences","Shifted 21 bp"))+
   scale_y_reverse(breaks=0:3,labels=settings$display)+coord_cartesian(ylim=c(-1.18,3.62),xlim=c(-.36,2.2),expand=FALSE)+
   labs(title="D    Which strand has the only modified call?",x="Orientation odds in gain vs loss regions (log₂)",y=NULL)+
   look+theme(panel.grid.major.y=element_blank(),legend.justification=c(0,1),legend.position.inside=c(0,1))
caption <- paste("A and B match the written 8-mer and other-mouse DNA levels. The two points per group are individual mice.",
    "C averages paired calls within each source group. D compares discordant draws across sources within identical 8-mers.",
    "Intervals use 19 chromosome omissions. Two strand calls can come from different DNA molecules.",sep="\n")
figure <- ((A+B)/(C+D))+plot_annotation(
     title="The strand difference depends on the normal direction of development",
     subtitle="Mouse cerebellum   •   Separate control pools define a normal gain or loss of at least 20 percentage points between P12 and adulthood.",
     caption=caption,theme=theme(plot.title=element_text(size=17,face="bold",colour=ink),
        plot.subtitle=element_text(size=11,colour="#526678"),plot.margin=margin(16,16,16,16),
        plot.caption=element_text(hjust=0,colour="#526678",size=10,lineheight=1.22)))
ggsave(file.path(folder,"orientation.pdf"),figure,width=13.5,height=9.6,device=cairo_pdf)
ggsave(file.path(folder,"orientation.png"),figure,width=13.5,height=9.6,dpi=160)
cat("Saved observed positions and intervals for the four panels in",folder,"\n")
