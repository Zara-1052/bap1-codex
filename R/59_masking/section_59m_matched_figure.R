# 59_masking/section_59m_matched_figure.R
# Are the adult DNA responses opposite when local H2AK119ub gains are similar?
# Unit: one library, one cumulative cut, one pool comparison or one screen.
# Inputs: 59j estimates, 59k library means, 59l support and weighted curves.
# Outputs: 59_masking/figures/{libraries,curves,dna,sensitivity}.tsv, matched_reads.pdf and .png
# Working directory: research/R
# Rscript 59_masking/section_59m_matched_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "59_masking/tables"
figures <- "59_masking/figures"
dir.create(figures,showWarnings=FALSE)
arms <- c("KR","Ac")
colours <- c(KR="#6b389e",Ac="#007866")
ink <- "#182c41"
grey <- "#526a81"
title <- "Similar H2AK119ub gains accompany opposite changes in DNA modification"
read_table <- function(name) data.table::fread(file.path(tables,paste0(name,".tsv.gz")),data.table=FALSE)
read_plot <- function(name) read.delim(file.path(figures,paste0(name,".tsv")))
base <- theme_minimal(base_size=11)+theme(
  plot.title=element_text(colour=ink,face="bold",size=12.5,margin=margin(b=10)),
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  axis.text=element_text(colour=ink),axis.title=element_text(size=10.5,colour=ink),
  axis.title.y=element_text(margin=margin(r=8)),axis.title.x=element_text(margin=margin(t=7)),
  plot.margin=margin(10,13,8,10),legend.position="none")

# 1. Plot the library values for both arms. Pair number gives the
# horizontal offset only. Do not count these as independent selections.
libraries <- read_table("checked_libraries") %>%
  filter(tag=="ub_6",scenario=="read_only") %>%
  group_by(group,gt) %>% arrange(pair,.by_group=TRUE) %>%
  mutate(center=match(group,arms)-1+if_else(gt=="control",-.1,.1),
         x=center+(pair-3.5)*.0288,mean_cpm=mean(cpm)) %>% ungroup()
stopifnot(nrow(libraries)==24,n_distinct(libraries$run)==12,all(table(libraries$group,libraries$pair)==2))
print(select(libraries,run,pair,gt,group,cpm,mean_cpm))
write_precise(libraries,file.path(figures,"libraries.tsv"))
lib <- read_plot("libraries")
A <- ggplot(lib,aes(colour=gt))+
  geom_point(aes(x,cpm,shape=gt),size=2.4)+
  geom_segment(data=distinct(lib,gt,center,mean_cpm),
    aes(x=center-.086,xend=center+.086,y=mean_cpm,yend=mean_cpm),linewidth=.95)+
  scale_colour_manual(values=c(control="#08648f",mutant="#b8512a"),name=NULL)+
  scale_shape_manual(values=c(control=16,mutant=15),name=NULL)+
  scale_x_continuous(breaks=0:1,labels=c("H3K4me3 + RING1B ↑","H3K27ac ↓"))+
  coord_cartesian(xlim=c(-.43,1.43),ylim=c(1.33,3.72),expand=FALSE)+
  labs(title="A   H2AK119ub by library",x=NULL,y="Weighted mean fragments per million")+
  base+theme(legend.position="inside",legend.position.inside=c(.5,.96),legend.direction="horizontal")

# 2. Each curve averages the eight cumulative weights at a fixed value,
# giving equal influence to assignments with different numbers of loci.
curves <- read_table("checked_curves") %>% group_by(variable,arm,cut) %>%
  summarise(n=n(),percent=100*mean(cdf),.groups="drop")
stopifnot(all(curves$n==8L))
write_precise(curves,file.path(figures,"curves.tsv"))
cdf <- read_plot("curves")
draw_curve <- function(field,label,xlabel,limits,reference) {
  x <- filter(cdf,variable==field)
  for (group in arms) stopifnot(all(diff(x$percent[x$arm==group])>=-1e-8))
  ggplot(x,aes(cut,percent,colour=arm,linetype=arm))+
    geom_vline(xintercept=reference,colour=grey,linetype=3)+geom_line(linewidth=1.1)+
    scale_colour_manual(values=colours)+scale_linetype_manual(values=c(KR=1,Ac=2))+
    coord_cartesian(xlim=limits,ylim=c(-3,103),expand=FALSE)+
    labs(title=label,x=xlabel,y="Matched weight at or below (%)")+base
}
B <- draw_curve("lab_logFC","B   H2AK119ub distributions",
                "Change in log₂ (fragments per million + 0.25)",c(.38,1.86),.5)
C <- draw_curve("total_adult","C   DNA distributions",
                "Total modified CG change (points)",c(-40,40),0)

# 3. The two choices of P12 screening pools reuse each adult mutant
# and control. Show those adult pairs once, averaging the two estimates.
groups <- read_table("checked_support") %>%
  filter(scenario=="read_only",tag=="ub_6",adjustment=="original")
sizes <- groups %>% group_by(arm) %>% summarise(small=min(n),large=max(n))
print(sizes)
dna <- groups %>% group_by(arm,pair) %>%
  summarise(uses=n(),across(c(total_adult,mc_adult,hmc_adult),mean),.groups="drop")
stopifnot(nrow(dna)==8,all(dna$uses==2))
fields <- c("total_adult","mc_adult","hmc_adult")
points <- bind_rows(lapply(seq_along(fields),function(i) {
  data.frame(arm=dna$arm,pair=dna$pair,term=fields[i],value=dna[[fields[i]]],
             center=i-1+ifelse(dna$arm=="KR",-.15,.15))
})) %>% mutate(x=center+(match(pair,c("F1","F2","M1","M2"))-2.5)*.045,sex=substr(pair,1,1)) %>%
  group_by(arm,term) %>% mutate(average=mean(value),label_y=if(mean(value)>0) max(value)+.82 else min(value)-.9) %>%
  ungroup()
write_precise(points,file.path(figures,"dna.tsv"))
pools <- read_plot("dna")
labels <- distinct(pools,arm,center,average,label_y)
D <- ggplot(pools,aes(colour=arm))+
  geom_hline(yintercept=0,linetype=2,colour=grey)+
  geom_point(aes(x,value,shape=sex),size=2.7)+
  geom_segment(data=labels,aes(x=center-.11,xend=center+.11,y=average,yend=average),linewidth=.9)+
  geom_text(data=labels,aes(center,label_y,label=sprintf("%+.2f",average),
                    vjust=ifelse(average>0,0,1)),fontface="bold",size=3.5)+
  scale_colour_manual(values=colours)+scale_shape_manual(values=c(F=15,M=16))+
  scale_x_continuous(breaks=0:2,labels=c("Total modified CG","5mCG","5hmCG"))+
  coord_cartesian(xlim=c(-.51,2.51),ylim=c(-10.8,12.3),expand=FALSE)+
  labs(title="D   Mutant minus control in four adult pool comparisons",x=NULL,
       y="DNA difference (percentage points)")+base

# 4. Requiring both maps changes the H2AK119ub libraries. The two
# collection splits instead vary the age used for chromatin selection.
tests <- data.frame(tag=c("ub_6","ub_3","ub_6","ub_6","ub_6"),
    method=c("read_only","read_only","select_young","select_older","high"),
    label=c("All six pairs","Three pairs, both maps","Select on P50 and P55",
            "Select on P60 and P68","Also require a gain peak"),y=5:1)
responses <- bind_rows(lapply(unique(tests$tag),function(tag)
   mutate(read_table(paste0("rematch_",tag,"_estimates")),tag=tag))) %>%
  filter(arm=="difference",term=="total_adult") %>%
  select(tag,method=scenario,effect=value,lo,hi)
sensitivity <- left_join(tests,responses,by=c("tag","method"),relationship="one-to-one")
stopifnot(all(is.finite(sensitivity$effect)))
print(sensitivity)
write_precise(sensitivity,file.path(figures,"sensitivity.tsv"))
forest <- read_plot("sensitivity")
E <- ggplot(forest,aes(y=y))+
   geom_vline(xintercept=0,linetype=3,colour=grey)+
   geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.9,colour="#08648f")+
   geom_point(aes(x=effect),colour="#08648f",size=3)+
   geom_text(aes(x=.36,label=sprintf("%.2f",effect)),hjust=0,fontface="bold",colour=ink,size=3.5)+
   scale_y_continuous(breaks=forest$y,labels=forest$label)+
   scale_x_continuous(breaks=seq(-16,0,by=4))+
   coord_cartesian(xlim=c(-18,4.2),ylim=c(.4,5.6),expand=FALSE)+
   labs(title="E   Difference in total DNA response",x="KR minus Ac (percentage points)",y=NULL)+base

# 5. State the selection and the conditioning explicitly. The two
# marker groups exclude their intersection.
range_label <- function(arm_name) {
  z <- sizes[sizes$arm==arm_name, ]
  paste(format(z$small,big.mark=","),format(z$large,big.mark=","),sep="–")
}
subtitle <- sprintf(paste0("Adult Bap1 mutant minus control    •    Control gain ≥20 points from P12 to adult    •    500 bp DNA windows, central 1 kb CUT&RUN\n",
  "KR   Higher H3K4me3 and RING1B (%s windows, purple solid)      Ac   Lower H3K27ac (%s, green dashed)"),
  range_label("KR"),range_label("Ac"))
caption <- paste("A–D use six libraries per genotype and select increases >0.5 log₂ with ≥18 combined fragments. Windows meeting both marker definitions are excluded.",
  "B and C average eight overlapping assignments. D shows female squares, male circles and horizontal means. E shows 95% chromosome intervals with weights and animals fixed.",
  "These measurements cannot establish an absolute change per neuron or determine which change occurred first.",sep="\n")
plot <- ((A+B+C)/(D+E))+plot_annotation(title=title,subtitle=subtitle,caption=caption,
    theme=theme(plot.title=element_text(size=19,face="bold",colour=ink),
      plot.subtitle=element_text(size=11.7,colour=grey,lineheight=1.3,margin=margin(b=11)),
      plot.caption=element_text(hjust=0,size=10.2,colour=grey,lineheight=1.25,margin=margin(t=13)),
      plot.margin=margin(18,20,16,20)))
ggsave(file.path(figures,"matched_reads.pdf"),plot,width=14.2,height=9.1,device=cairo_pdf)
ggsave(file.path(figures,"matched_reads.png"),plot,width=14.2,height=9.1,dpi=160)
cat("Saved all five panels and their plotting tables in",figures,"\n")
