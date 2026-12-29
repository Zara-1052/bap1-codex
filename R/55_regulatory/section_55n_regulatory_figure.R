# 55_regulatory/section_55n_regulatory_figure.R
# Do opposing mean effects characterize individual windows as well?
# Unit: weighted mean per group and observed pool, or one disjoint physical pair.
# Inputs: 55b support, 55c effects, 55m verified pair measurements.
# Outputs: 55_regulatory/tables/{figure_groups.tsv,plot_data.rds} and figures/matched.pdf
# Working directory: research/R
# Rscript 55_regulatory/section_55n_regulatory_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "55_regulatory/tables"
figures <- "55_regulatory/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
main <- read.delim(file.path(tables,"gain_quadratic_main_effects.tsv.gz"))
support <- read.delim(file.path(tables,"gain_quadratic_main_support.tsv.gz"))
pairs <- read.delim(file.path(tables,"figure_individual_pairs.tsv.gz"))
model_names <- c(covered="Unadjusted",calibrated="Normal DNA and sequence",
       normal="+ Independent normal profiles",control="+ Control chromatin",
       ub="+ H2AK119ub change",active="+ ATAC change",full="+ Other histone changes")
pools <- c("M1","M2","F1","F2")
ink <- "#233C51"
arms <- c(case="#673A8C",other="#107663")
genotypes <- c(ctrl="#32638A",mut="#AB482D")

# 1. Reread exactly the estimates shown. The first three panels use
# the primary calibrated fit. The last panel uses a common-coverage
# subset so the series of adjustments starts at the same available sites.
endpoints <- c("total_P12_ctrl","total_adult_ctrl","total_P12_mut","total_adult_mut",
               "total_adult","mc_adult","hmc_adult")
groups <- filter(main,mode=="core",model=="calibrated",arm!="difference",endpoint %in% endpoints)
ess <- support %>% filter(mode=="common") %>% group_by(model) %>%
   summarise(min_ess=min(ess_case,ess_control),supported=all(status=="supported"),n=n(),.groups="drop")
stopifnot(nrow(groups)==14,all(ess$n==8 & ess$supported),max(abs(rowMeans(groups[pools])-groups$value))<1e-7)
sensitivity <- filter(main,mode=="common",arm=="difference",endpoint=="total_adult") %>%
   left_join(select(ess,model,min_ess),by="model",relationship="one-to-one")
write_precise(bind_rows(groups,sensitivity),file.path(tables,"figure_groups.tsv"))
print(select(sensitivity,model,value,lo,hi,min_ess))

# 2. Show each real pool once. Offset the two groups horizontally so
# the arm and batch symbols remain visible when their means are close.
trajectory <- groups %>% filter(grepl("_(ctrl|mut)$",endpoint)) %>%
  mutate(stage=if_else(grepl("P12",endpoint),0,1),gt=sub(".*_","",endpoint),
         position=stage+if_else(gt=="ctrl",-.095,.095),
         label_x=position+if_else(gt=="ctrl",-.035,.035),
         bottom=gt=="mut" & (stage==0 | arm=="case"),
         text=if_else(bottom,pmin(M1,M2,F1,F2)-3.2,pmax(M1,M2,F1,F2)+3.2))
chemistry <- groups %>% filter(endpoint %in% c("total_adult","mc_adult","hmc_adult")) %>%
  mutate(type=match(endpoint,c("total_adult","mc_adult","hmc_adult")),
         position=type+if_else(arm=="case",-1,1)*if_else(type==3,.18,.14),
         text=case_when(type==3 & arm=="other"~1.1,value<0~pmin(M1,M2,F1,F2)-1.18,
                        TRUE~pmax(M1,M2,F1,F2)+1.18))
pool_points <- function(x) {
  x %>% tidyr::pivot_longer(all_of(pools),names_to="pool",values_to="measured") %>%
    mutate(sex=substr(pool,1,1),offset=seq(-.064,.064,length.out=4)[match(pool,pools)])
}
trajectory_points <- pool_points(trajectory)
chemical_points <- pool_points(chemistry)

# 3. First screen only. Classify both sexes before plotting their mean.
# A lower value on the x axis than on the y axis is a weaker requirement.
points <- pairs %>% filter(screen==11) %>%
   mutate(direction=case_when(rate_both_expected_0_joint~"Both predicted signs",
                     rate_both_reverse_0_joint~"Both reversed",TRUE~"Other"),
          direction=factor(direction,levels=c("Other","Both predicted signs","Both reversed"))) %>%
   arrange(direction)
stopifnot(!any(points$rate_both_expected_0_joint & points$rate_both_reverse_0_joint))
print(count(points,direction))
forest <- sensitivity %>% filter(model %in% names(model_names)) %>%
  mutate(position=8-match(model,names(model_names))) %>% arrange(desc(position))
saveRDS(list(trajectory=trajectory,trajectory_points=trajectory_points,chemistry=chemistry,
       chemical_points=chemical_points,points=points,forest=forest),file.path(tables,"plot_data.rds"))

# 4. Link the four means to the pool symbols. The age paths connect
# distinct mice. Horizontal bars at the means do not indicate uncertainty.
theme_study <- theme_minimal(base_size=10.5)+
  theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
     plot.title=element_text(face="bold",colour=ink,size=12.5),
     axis.title=element_text(colour=ink),legend.title=element_blank(),
     legend.position="bottom",legend.text=element_text(size=9),legend.key.width=grid::unit(.42,"cm"),
     plot.margin=margin(7,11,8,8))
draw_age <- function(group,title) {
  data <- filter(trajectory,arm==group)
  observed <- filter(trajectory_points,arm==group)
  ggplot(data,aes(position,value,colour=gt))+
    geom_line(aes(group=gt),linewidth=.7)+
    geom_segment(aes(x=position-.09,xend=position+.09,yend=value),linewidth=.9)+
    geom_point(data=observed,aes(x=position+offset,y=measured,shape=sex),size=2.25)+
    geom_text(aes(x=label_x,y=text,label=sprintf("%.1f",value)),size=3.1,fontface="bold",show.legend=FALSE)+
    scale_colour_manual(values=genotypes,labels=c("Control","Mutant"))+
    scale_shape_manual(values=c(F=15,M=16),guide="none")+
    scale_x_continuous(breaks=0:1,labels=c("P12","Adult"),limits=c(-.32,1.32))+
    scale_y_continuous(breaks=seq(20,70,10),limits=c(20,79))+
    labs(x=NULL,y="Total modified CG (%)",title=title)+theme_study
}
A <- draw_age("case","A   H3K4me3 and RING1B gain")
B <- draw_age("other","B   H3K27ac loss")
C <- ggplot(chemistry,aes(position,value,colour=arm))+
  geom_hline(yintercept=0,colour="grey65")+
  geom_segment(aes(x=position-.09,xend=position+.09,yend=value),linewidth=.9)+
  geom_point(data=chemical_points,aes(x=position+offset,y=measured,shape=sex),size=2.1)+
  geom_text(aes(y=text,label=sprintf("%+.2f",value)),size=3,fontface="bold",show.legend=FALSE)+
  scale_shape_manual(values=c(F=15,M=16),guide="none")+
  scale_colour_manual(values=arms,labels=c("Group A","Group B"))+
  scale_x_continuous(breaks=1:3,labels=c("Total","5mCG","5hmCG"),limits=c(.55,3.57))+
  scale_y_continuous(limits=c(-12.2,11),breaks=seq(-10,10,5))+
  labs(title="C   Adult changes by modification",x=NULL,y="Mutant − control (points)")+theme_study

# 5. The paired scatter and the weighted sensitivity estimates use
# different samples of windows. Only the interval plot shows uncertainty.
limits <- function(v) c(floor(min(v)/10)*10-3,ceiling(max(v)/10)*10+3)
legend <- table(points$direction)
D <- ggplot(points,aes(KR_average,Ac_average,colour=direction))+
  geom_hline(yintercept=0,colour="grey58")+geom_vline(xintercept=0,colour="grey58")+
  geom_point(alpha=.68,size=1.18,shape=16)+
  scale_colour_manual(values=c("#A2B5C4","#107663","#BA442D"),
      labels=paste0(names(legend),"  ",format(as.integer(legend),big.mark=",",trim=TRUE)))+
  guides(colour=guide_legend(override.aes=list(size=2.6,alpha=1)))+
  scale_x_continuous(limits=limits(points$KR_average),expand=c(0,0))+
  scale_y_continuous(limits=limits(points$Ac_average),expand=c(0,0))+
  labs(title="D   How often do both signs recur?",x="Group A adult effect (points)",
       y="Group B adult effect (points)")+theme_study
E <- ggplot(forest,aes(value,position))+
  geom_vline(xintercept=0,linetype="dashed",colour="grey58")+
  geom_segment(aes(x=lo,xend=hi,yend=position),linewidth=.9,colour=ink)+
  geom_point(size=3,shape=21,fill=ink,colour="white")+
  geom_text(aes(x=3.5,label=sprintf("%.2f",value)),hjust=1,colour=ink,size=3.15)+
  geom_text(aes(x=7.8,label=format(round(min_ess),big.mark=",",trim=TRUE)),hjust=1,size=3.15,colour="#50697A")+
  annotate("text",x=c(3.5,7.8),y=7.9,label=c("Effect","Min. ESS"),hjust=1,size=3,colour="#50697A")+
  scale_y_continuous(breaks=7:1,labels=unname(model_names),limits=c(.45,8.25))+
  scale_x_continuous(breaks=seq(-18,0,3),limits=c(-19.8,8.15))+
  labs(title="E   Adjustment for other measured differences",y=NULL,
       x="Group A − group B in adult effect (points)")+theme_study+theme(panel.grid.major.y=element_blank())
figure <- ((A | B | C) / (D | E)) + plot_layout(heights=c(1,1.13))+
  plot_annotation(title="Similar normal CG levels, opposite responses to Bap1 loss",
    subtitle="Cerebellar evoC   /   500 bp windows normally gaining at least 20 points of modified CG",
    caption=paste("A–C   Circles show male pools and squares show female pools. Four pools contribute per age and genotype. Ages represent different mice.",
     "D   Each point shows one pair in the first chemistry match. Colours require both signs separately in both sexes.",
     "E   Common coverage with 95% chromosome intervals. ESS is effective sample size. Adjustment for mutant responses cannot establish mediation.",sep="\n"),
    theme=theme(plot.title=element_text(face="bold",size=18,colour=ink),
                plot.subtitle=element_text(colour=ink),plot.caption=element_text(size=9.5,hjust=0,lineheight=1.25),
                plot.margin=margin(14,18,16,18)))
path <- file.path(figures,"matched.pdf")
ggsave(path,figure,width=14,height=9.4,device=cairo_pdf)
cat("Saved",path,"\n")
