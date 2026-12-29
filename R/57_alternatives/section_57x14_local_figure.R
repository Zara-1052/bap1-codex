# 57_alternatives/section_57x14_local_figure.R
# Why does a failed local rescaling test leave room for different mixtures?
# Unit: one local contrast ratio or one point on a fixed conditional odds curve.
# Inputs: 57x02 means, 57x07 mixtures, 57x01 and 57x02 support tables.
# Outputs: 57_alternatives/figures/alternatives.{pdf,png}, local_means.tsv, local_pairs.tsv,
# constant_odds_curve.tsv, state_points.tsv and labels.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x14_local_figure.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
source("shared/precision.R")
tables <- "57_alternatives/tables"
folder <- "57_alternatives/figures"
dir.create(folder,showWarnings=FALSE)
read_table <- function(name) read.delim(file.path(tables,name))
local <- read_table("local.tsv")
support <- read_table("local_screens.tsv.gz")
targets <- read_table("targets.tsv")
mix <- read_table("mixture_examples.tsv")
colors <- c(M1="#44839F",M2="#125373",F1="#DC9048",F2="#B45712")
ink <- "#172D3B"
palette <- c(Low="#405967",High="#405967",Control="#175478",Mutant="#B45712")

# 1. In a common local rescaling the cross-products agree even if
# different pairs have different scaling factors. A ratio of the two
# averages is separate from the two directly measured ratios.
local_subset <- function(d) filter(d,group=="gain",minimum==3,separation=="all",orientation=="other_sex")
pairs <- local_subset(support)$distinct_pairs
measures <- c("gap_ratio","neighbor_ratio","ratio_of_products")
means <- local_subset(local) %>% filter(metric %in% measures) %>%
   mutate(y=3L-match(metric,measures),label=sprintf("%.3f",value))
points <- tidyr::pivot_longer(means,all_of(names(colors)),names_to="pair",values_to="ratio") %>%
   mutate(ordinate=y+c(.24,.12,-.12,-.24)[match(pair,names(colors))])
stopifnot(nrow(means)==3L,nrow(points)==12L,length(pairs)==8)
print(means[,c("metric","value","chr_lo","chr_hi")])
write_precise(means,file.path(folder,"local_means.tsv"))
write_precise(points,file.path(folder,"local_pairs.tsv"))
limits <- function(x) paste(format(range(x),big.mark=",",trim=TRUE),collapse="–")
theme_panels <- theme_minimal(base_size=11.7)+theme(panel.grid.minor=element_blank(),
      axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
      plot.title=element_text(colour=ink,size=13,face="bold"),plot.subtitle=element_text(size=10.5),
      plot.margin=margin(14,12,8,12),legend.position="bottom",legend.margin=margin(2,0,0,0))
A <- ggplot()+geom_vline(xintercept=1,linetype=2,linewidth=.42,colour="#72828D")+
    geom_errorbar(data=means,aes(y=y,xmin=chr_lo,xmax=chr_hi),orientation="y",width=.09,colour=ink,linewidth=.65)+
    geom_point(data=means,aes(value,y),shape=18,size=3.6,colour=ink)+
    geom_point(data=points,aes(ratio,ordinate,colour=pair,shape=pair),size=2.45)+
    geom_text(data=means,aes(.84,y,label=label),colour=ink,size=3.6)+
    scale_y_continuous(breaks=2:0,labels=c("Strand gap\nat one CpG","Difference between\nneighboring CpG means","Ratio of\ncross-products"))+
    scale_x_continuous(breaks=seq(.60,1,.05))+coord_cartesian(xlim=c(.60,1.035),ylim=c(-.45,2.45),expand=FALSE)+
    scale_colour_manual(values=colors)+scale_shape_manual(values=c(M1=16,M2=17,F1=16,F2=17))+
    labs(title="A    The strand gap shrinks more",subtitle=paste(limits(pairs),"consecutive pairs at normal gains"),
         x="Ratio (first two rows are mutant / control)",y=NULL,colour=NULL,shape=NULL)+
    theme_panels+theme(panel.grid.major.y=element_blank(),legend.key.width=grid::unit(13,"pt"))

# 2. The endpoints on this curve have identical conditional odds ratios.
# The mean between them can leave the curve. The dashed line is the
# family of mixtures of those two illustrative states.
r <- subset(mix,pair=="average")
theta <- r$conditional_OR
gap <- function(u) u*theta/(1+(theta-1)*u)-u
p <- seq(0,1,length.out=401L)
curve <- data.frame(other_percent=100*p,gap_pp=100*gap(p))
stopifnot(abs(gap(r$ctrl_U)-(r$ctrl_F-r$ctrl_U))<1e-10,
   abs(r$mix_prob_low*gap(r$low_U)+r$mix_prob_high*gap(r$high_U)-(r$mut_F-r$mut_U))<1e-10)
state <- data.frame(type=c("Low","High","Control","Mutant"),other=100*c(r$low_U,r$high_U,r$ctrl_U,r$mut_U),
      gap=100*c(gap(r$low_U),gap(r$high_U),r$ctrl_F-r$ctrl_U,r$mut_F-r$mut_U),
      weight=c(r$mix_prob_low,r$mix_prob_high,NA,NA),label_x=c(16,79,79,55),label_y=c(10.6,2.0,9.65,4.3))
state$label <- c(sprintf(c("Low state\n%.2f%%","High state\n%.2f%%"),100*state$weight[1:2]),
                 sprintf(c("Control\n%.2f points","Mutant\n%.2f points"),state$gap[3:4]))
label <- data.frame(theta,minimum_pairs=min(pairs),maximum_pairs=max(pairs),
               minimum_sites=min(targets$sites),maximum_sites=max(targets$sites))
print(state)
write_precise(curve,file.path(folder,"constant_odds_curve.tsv"))
write_precise(state,file.path(folder,"state_points.tsv"))
write_precise(label,file.path(folder,"labels.tsv"))
B <- ggplot()+geom_line(data=curve,aes(other_percent,gap_pp),linewidth=.94,colour="#38726C")+
    geom_line(data=state[1:2,],aes(other,gap),linetype=2,linewidth=.55,colour="#849097")+
    geom_point(data=state,aes(other,gap,shape=type,colour=type),size=3.1,fill="white")+
    geom_text(data=state,aes(label_x,label_y,label=label,colour=type),lineheight=1.02,size=3.23)+
    scale_colour_manual(values=palette)+scale_shape_manual(values=c(Low=22,High=22,Control=16,Mutant=18))+
    annotate("text",x=46,y=12.4,label=sprintf("Fixed odds ratio %.3f",theta),colour="#38726C",size=3.6)+
    coord_cartesian(xlim=c(0,100),ylim=c(0,13.2),expand=FALSE)+scale_y_continuous(breaks=seq(0,12,2))+
    scale_x_continuous(breaks=seq(0,100,20))+labs(title="B    A mixture fits the mean gap",
       subtitle=paste(limits(targets$sites),"strong-preference CpGs at normal gains"),
       x="Other strand modified (%)",y="Favored minus other strand (points)")+
    theme_panels+theme(panel.grid.major.x=element_blank(),legend.position="none")
figure <- A+B+plot_annotation(caption=paste("Diamonds in A show means with 95% chromosome intervals.",
   "Open squares in B show hypothetical states. Their weights do not estimate cell abundances."),
   theme=theme(plot.caption=element_text(hjust=.5,size=10,colour=ink),plot.margin=margin(6,14,14,8)))
ggsave(file.path(folder,"alternatives.pdf"),figure,width=12.2,height=5.25,device=cairo_pdf)
ggsave(file.path(folder,"alternatives.png"),figure,width=12.2,height=5.25,dpi=170)
cat("Saved the two comparisons and figure data in",folder,"\n")
