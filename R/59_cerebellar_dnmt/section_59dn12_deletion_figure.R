# 59_cerebellar_dnmt/section_59dn12_deletion_figure.R
# How do large total changes compare with the more uncertain strand response?
# Unit: one sparse library for a total, or one equal-weighted genotype difference for a slope.
# Inputs: 59dn03 support, 59dn04 effects and 59dn07 balanced_effects.
# Outputs: 59_cerebellar_dnmt/figures/gabel.pdf and .png, figure.tsv,
# library_points.tsv and slope_intervals.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn12_deletion_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("59_cerebellar_dnmt/cerebellar_profiles.R")
folder <- "59_cerebellar_dnmt/figures"
dir.create(folder,showWarnings=FALSE)
effects <- read.delim(file.path(dnmt_tables,"effects.tsv.gz"))
balanced <- read.delim(file.path(dnmt_tables,"balanced_effects.tsv.gz"))
coverage <- read.delim(file.path(dnmt_tables,"support.tsv.gz"))
groups <- c("gain","gain_KR","gain_Aclow","gain_neither_noac","stable","loss")
samples <- dnmt_names[1:4]
ink <- "#1B293A"
green <- "#007B69"
soft <- "#526678"
style <- theme_minimal(base_size=11.8)+theme(
  panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
  panel.grid.major.x=element_line(linewidth=.36,colour="#DAE2E9"),
  axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
  plot.title=element_text(size=13.2,face="bold",colour=ink,margin=margin(b=10)),
  plot.margin=margin(8,12,8,10))

# 1. The four floxed and deletion libraries contribute one mean
# each. Keep their identities across all six regional groups.
totals <- effects %>% filter(mode=="observed",sample %in% samples,group %in% groups,metric=="T")
stopifnot(nrow(totals)==24L,all(table(totals$group,totals$sample)==1L))
points <- totals %>% mutate(y=match(group,groups)-1+c(-.16,.05,-.05,.16)[match(sample,samples)])
write_precise(points,file.path(folder,"library_points.tsv"))
colors <- setNames(rep(c("#18608A","#B7462F"),each=2),samples)
labels <- c("Flox 1","Flox 2","Del 1","Del 2")
A <- ggplot(points,aes(value,y,fill=sample,shape=sample))+
  geom_hline(yintercept=3.5,colour="#DAE2E9",linewidth=.45)+
  geom_point(size=3.1,stroke=.4,colour="white")+
  scale_fill_manual(NULL,values=colors,breaks=samples,labels=labels)+
  scale_shape_manual(NULL,values=setNames(c(21,24,21,24),samples),breaks=samples,labels=labels)+
  scale_y_reverse(breaks=0:5,labels=c("Gain","Gain, KR","Gain, Aclow","Gain, none","Stable","Loss"))+
  scale_x_continuous(breaks=seq(0,70,10))+
  coord_cartesian(xlim=c(-1,76),ylim=c(-1.28,5.55),expand=FALSE)+
  labs(title="A    Total modified CG by library",x="Protected C at CG sites (%)",y=NULL)+style+
  theme(legend.position="inside",legend.direction="horizontal",legend.position.inside=c(.50,.94),
        legend.background=element_rect(fill="white",colour=NA),legend.text=element_text(size=10),
        legend.spacing.x=grid::unit(2,"pt"),legend.key.width=grid::unit(15,"pt"))

# 2. The first three rows use measured paired dyads. The exact
# matching row uses the same word in both orientations across the
# four libraries. Keep the post hoc displaced correction last.
spec <- data.frame(mode=c("paired","paired","paired","unit_pair","He","motif","He"),
        group=c("gain","stable","gain_minus_stable",rep("gain",4)),
        metric=c("A","A","A","A","A_centered","A","A21_centered"))
matched <- balanced %>% filter(method=="motif",match=="gain") %>% rename(mode=method) %>%
       select(all_of(names(effects)))
slopes <- spec %>% inner_join(filter(bind_rows(effects,matched),sample=="difference"),
                    by=c("mode","group","metric"),relationship="one-to-one")
stopifnot(nrow(slopes)==7L)
table <- bind_rows(mutate(totals,panel="A"),mutate(slopes,panel="B"))
write_precise(table,file.path(folder,"figure.tsv"))
bars <- slopes %>% mutate(y=c(0,1,2,3.85,4.85,5.85,6.85),
           label=c("Gain","Stable","Gain minus stable","One call per strand","Normal T and mean shift",
                   "Matched 8-mers","Shifted control, +21 bp"),
           color=if_else(y<=2,ink,green),text=sub("-","−",sprintf("%+.2f",value),fixed=TRUE))
print(bars[c("label","value","lo","hi")])
write_precise(bars,file.path(folder,"slope_intervals.tsv"))
B <- ggplot(bars,aes(value,y,colour=color))+
  geom_vline(xintercept=0,colour=soft,linewidth=.46)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.72)+geom_point(size=2.8)+
  geom_text(aes(x=2.35,label=text),hjust=0,size=3.25)+scale_colour_identity()+
  annotate("text",x=-10.3,y=-.85,label="Both strands observed at each CpG",size=3.4,hjust=0,colour=ink,fontface="bold")+
  annotate("text",x=-10.3,y=3.05,label="Checks in gain windows",size=3.4,hjust=0,colour=green,fontface="bold")+
  scale_y_reverse(breaks=bars$y,labels=bars$label)+scale_x_continuous(breaks=seq(-10,2,2))+
  coord_cartesian(xlim=c(-10.5,2.1),ylim=c(-1.27,7.45),expand=FALSE,clip="off")+
  labs(title="B    Change in DNMT3A strand slope",x="Deletion − control (points per score SD)",y=NULL)+
  style+theme(plot.margin=margin(8,52,8,15))
sizes <- coverage %>% filter(mode=="paired",group=="gain",sample %in% samples)
caption <- paste(sprintf("Four P12-to-adult screens. The paired gain comparison uses %d–%d CpGs per library and screen.",
      min(sizes$dyads),max(sizes$dyads)),
      "Intervals omit chromosomes and hold the four libraries fixed. Centered and matched comparisons include single strands.",
      "KR combines higher H3K4me3 and RING1B. Aclow marks lower H3K27ac. The two groups exclude their overlap.",sep="\n")
plot <- (A+B)+plot_layout(widths=c(1,1.04))+plot_annotation(
     title="Whole cerebellum after neural Dnmt3a deletion",
     subtitle="10–11 weeks   •   Two floxed controls and two Nestin-Cre deletion libraries   •   Normal developmental groups defined in other animals",
     caption=caption,theme=theme(plot.title=element_text(size=18,face="bold",colour=ink),
       plot.subtitle=element_text(size=11,colour=soft,margin=margin(b=12)),
       plot.caption=element_text(hjust=0,colour=soft,size=10.5,lineheight=1.28),
       plot.margin=margin(14,16,14,15)))
ggsave(file.path(folder,"gabel.pdf"),plot,width=12.4,height=5.8,device=cairo_pdf)
ggsave(file.path(folder,"gabel.png"),plot,width=12.4,height=5.8,dpi=170)
cat("Saved all",nrow(table),"figure records and both formats under",folder,"\n")
