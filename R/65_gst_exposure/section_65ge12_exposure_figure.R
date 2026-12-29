# 65_gst_exposure/section_65ge12_exposure_figure.R
# Which DNA component differs between genes with and without a local GST gain?
# Unit    A measured gene, then a percentage-point contrast or odds ratio.
# Inputs  65ge08 original pool comparisons and 65ge09–11 restored tables.
# Outputs 65_gst_exposure/figures/{local_gains.pdf,genes.tsv,odds.tsv,contrasts.tsv,
#         chromosome_intervals.tsv,pool_intervals.tsv}.
# From research/R in cleave run
# Rscript 65_gst_exposure/section_65ge12_exposure_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("65_gst_exposure/local_inputs.R")
observed <- read_local("gst_genes.tsv.gz")
summary <- read_local("gst_confirmed.tsv")
effects <- read_local("restored_effects.tsv")
pools <- read_local("gst_pools.tsv")
pairs <- read_local("pool_changes.tsv")
folder <- "65_gst_exposure/figures"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
labels <- c(mc="5mCG",hmc="5hmCG",modc="Total modified CG")

# 1. A local GST gain requires a gain at an assigned peak inside
# the measured DNA interval. Show joint calls within each group and
# compare unbalanced and balanced odds on their own populations.
genes <- do.call(rbind,lapply(c(TRUE,FALSE),function(gain) {
  y <- observed$new_joint[observed$gain_local_new==gain]
  data.frame(group=if(gain) "GST gain" else "Other tested",n=length(y),
             selected=sum(y),rate=100*mean(y))
}))
genes$label <- sprintf("%s / %s",format(genes$selected,big.mark=",",trim=TRUE),
                           format(genes$n,big.mark=",",trim=TRUE))
stopifnot(genes$selected[1]==summary$gain_joint[1],genes$n[2]==summary$rest_n[1])
odds <- summary[c(1,3),]
odds$label <- c("All measured","Common support")
odds$text <- sprintf("%.2f [%.2f, %.2f]",odds$odds,odds$odds_low,odds$odds_high)
print(genes)
print(odds)
write_precise(genes,file.path(folder,"genes.tsv"))
write_precise(odds,file.path(folder,"odds.tsv"))

# 2. The genomic intervals omit autosomes. The paired intervals use
# the four pool differences. Plot them separately at the same center.
effects$label <- labels[sub("_delta$","",effects$mark)]
pools$label <- labels[pools$mark]
pairs$label <- labels[pairs$mark]
pairs$pair <- paste0(substr(toupper(pairs$sex),1,1),pairs$batch)
stopifnot(max(abs(effects$gap-pools$mean))<1e-10)
write_precise(effects,file.path(folder,"chromosome_intervals.tsv"))
write_precise(pools,file.path(folder,"pool_intervals.tsv"))
write_precise(pairs,file.path(folder,"contrasts.tsv"))
style <- theme_minimal(base_size=11)+theme(axis.text=element_text(colour="#1B3242"),
   panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=12),
   legend.position="bottom",plot.margin=margin(10,12,7,8))
rates <- ggplot(genes,aes(group,rate))+
   geom_col(width=.57,fill=c("#147978","#8FAAB5"))+
   geom_text(aes(label=label),vjust=-.4,size=3.5)+
   scale_y_continuous(limits=c(0,64),breaks=seq(0,60,20),expand=expansion(mult=c(0,.05)))+
   labs(title="A   Joint 5mCG gain and 5hmCG loss",x=NULL,y="Percent of measured genes")+
   style+theme(panel.grid.major.x=element_blank())
odds$label <- factor(odds$label,rev(odds$label))
or_plot <- ggplot(odds,aes(odds,label))+
   geom_vline(xintercept=1,linetype=2,colour="#81929B")+
   geom_errorbar(aes(xmin=odds_low,xmax=odds_high),orientation="y",width=.12,colour="#205277")+
   geom_point(size=3,colour="#205277")+geom_text(aes(label=text),vjust=-1.45,size=3.6)+
   scale_x_log10(limits=c(.85,3.8),breaks=c(1,1.5,2,2.5,3))+
   labs(title="B   Odds before and after balancing",x="Odds ratio for joint calls",y=NULL)+
   style+theme(panel.grid.major.y=element_blank())

# 3. Show individual pairs before interpreting a genomic average.
# The direction is the mutant-control difference in GST gain genes
# minus that same difference in all other locally tested genes.
effects$label <- factor(effects$label,rev(labels))
pools$label <- factor(pools$label,rev(labels))
pairs$label <- factor(pairs$label,rev(labels))
pairs$pair <- factor(pairs$pair,c("F1","F2","M1","M2"))
genome <- ggplot(effects,aes(gap,label))+
   geom_vline(xintercept=0,colour="#81929B")+
   geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.13,colour="#205277")+
   geom_point(size=3.1,colour="#205277")+
   scale_x_continuous(limits=c(-.6,2.6),breaks=c(-.5,0,1,2,2.5))+
   labs(title="C   Omit one autosome at a time",x="Difference in changes (points)",y=NULL)+
   style+theme(panel.grid.major.y=element_blank())
pool <- ggplot(pools,aes(mean,label))+
   geom_vline(xintercept=0,colour="#81929B")+
   geom_errorbar(aes(xmin=low,xmax=high),orientation="y",width=.13,colour="#77858D")+
   geom_point(data=pairs,aes(contrast_new,label,shape=pair,colour=pair),
      size=2.8,position=position_dodge(width=.46,orientation="y"))+
   scale_colour_manual(values=c("#167976","#164C64","#B9532C","#8A5C89"))+
   scale_x_continuous(limits=c(-.6,2.6),breaks=c(-.5,0,1,2,2.5))+
   labs(title="D   Compare four sex and batch pairs",x="Difference in changes (points)",
        y=NULL,colour=NULL,shape=NULL)+style+theme(panel.grid.major.y=element_blank())
display <- ((rates | or_plot) / (genome | pool))+
   plot_annotation(title="Local GST gain genes show a larger increase in 5mCG",
      subtitle="Panels C and D subtract the mean mutant–control change in other tested genes from that in GST gain genes.",
      caption=paste("A joint call requires both separate q values below 0.05 with the indicated signs.",
         "Panel B balances gene length, measured CpGs and local peak count.\n",
         "Bars in B and C are 95% chromosome-deletion intervals. The gray bars in D are paired 95% t intervals.",
         "F and M identify sex, 1 and 2 identify batch."),
      theme=theme(plot.title=element_text(face="bold",size=16),plot.caption=element_text(hjust=0)))
ggsave(file.path(folder,"local_gains.pdf"),display,width=11.7,height=7.7,device=cairo_pdf)
cat("Saved the local GST figure and five input tables in",folder,"\n")
