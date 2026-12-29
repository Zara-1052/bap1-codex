# 47_progression/section_47i_age_figure.R
# Does normal age change predict both the share and the total?
# Unit: a 5% group of 25 kb windows or one held-out test batch.
# Inputs: 47e region contrasts and 47g accuracy table.
# Outputs: 47_progression/tables/{split_bands,plotted_accuracy}.tsv,
# band_members.tsv.gz and figures/normal_and_early.pdf
# Working directory: research/R
# Rscript 47_progression/section_47i_age_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/decimal_input.R")
source("shared/precision.R")
source("shared/quantile_bins.R")
tables <- "47_progression/tables"
figures <- "47_progression/figures"
dir.create(figures,showWarnings=FALSE)
endpoints <- c(share="5hmCG share",total="5mCG + 5hmCG")
labels <- c(maturation="Age difference",earlier="Early genotype",joint_independent="Both differences",
            chemistry="Adult levels",chemistry_dev="Both control ages",chemistry_plus="Ages + early effect")

# 1. For a test in batch 1, use the control level in batch 2 to
# measure age. Add half the control shift to the two-batch mean to
# recover that level. Reversing the test reverses the sign here.
assign_bands <- function(panel,metric,held) {
  x <- tsv_decimal(file.path(tables,paste0(panel,"_",metric,".tsv.gz")))
  age <- x$ac+c(.5,-.5)[held]*x$ctrl_batch-x$yc
  group <- quantile_bins(age,20,drop_duplicates=FALSE)
  data.frame(panel,metric,test_batch=held,id=x$id,chrom=x$chrom,group,
             age,delta=x[[paste0("B",held)]])
}
example <- assign_bands("grid","share",1)
print(head(example))
print(table(example$group))
sets <- list()
for (panel in c("grid","genes","long")) for (metric in names(endpoints)) for (batch in 1:2)
  sets[[paste(panel,metric,batch)]] <- assign_bands(panel,metric,batch)
members <- bind_rows(sets)
bands <- members %>% group_by(panel,metric,test_batch,group) %>%
  summarise(age=mean(age),observed=mean(delta),n=n(),q10=quantile(delta,.1),
            q90=quantile(delta,.9),.groups="drop")
stopifnot(sum(bands$n)==nrow(members))
write_precise(members,file.path(tables,"band_members.tsv.gz"))
write_precise(bands,file.path(tables,"split_bands.tsv"),10)

# 2. Swapping batches leaves the eligible windows unchanged. The share
# excludes windows with too little modification. Show the observed range.
grid <- filter(bands,panel=="grid")
stopifnot(all(between(grid$observed,-5.35,2.15)))
counts <- grid %>% filter(test_batch==1) %>% group_by(metric) %>% summarise(n=sum(n))
title <- paste0(endpoints,"   ·   ",format(counts$n[match(names(endpoints),counts$metric)],big.mark=","),
                " windows")
grid$measure <- factor(grid$metric,levels=names(endpoints),labels=title)
relation <- ggplot(grid,aes(age,observed,col=factor(test_batch)))+
  geom_hline(yintercept=0,colour="grey65",linewidth=.4)+
  geom_vline(xintercept=0,colour="grey75",linewidth=.4)+
  geom_line(linewidth=.65)+geom_point(shape=21,fill="white",size=2.3,stroke=.85)+
  facet_wrap(~measure,nrow=1,scales="free_x")+
  coord_cartesian(ylim=c(-5.35,2.15))+
  scale_colour_manual(values=c("#18608a","#bb5536"),labels=c("Batch 1","Batch 2"))+
  labs(x="Control adult − P12 (percentage points)",y="Adult mutant − control (points)",
       colour="Test batch")+
  theme_minimal(base_size=11)+theme(legend.position="top",strip.text=element_text(face="bold"),
            panel.grid.minor=element_blank(),panel.spacing=grid::unit(2,"lines"))
print(range(grid$observed))

# 3. A line links two independent adult batch tests of one model.
# The horizontal position is the average score over P12 assignments.
accuracy <- read.delim(file.path(tables,"holdout_accuracy.tsv")) %>%
  filter(panel %in% c("grid","genes"),metric %in% names(endpoints),model %in% names(labels)) %>%
  mutate(row=7-match(model,names(labels))+if_else(metric=="share",.15,-.15),
         region=if_else(panel=="grid","25 kb windows","Coding gene bodies"))
stopifnot(nrow(accuracy)==48,all(between(accuracy$q2,-.025,.56)))
write_precise(accuracy,file.path(tables,"plotted_accuracy.tsv"))
scores <- ggplot(accuracy,aes(q2,row,colour=metric,group=interaction(metric,model)))+
  geom_vline(xintercept=0,colour="grey55",linewidth=.45)+
  geom_hline(yintercept=3.5,colour="grey80",linewidth=.45)+
  geom_line(linewidth=.8,orientation="x")+
  geom_point(aes(shape=factor(test_batch)),size=2.7,stroke=1,fill="white")+
  facet_wrap(~region,nrow=1)+
  scale_shape_manual(values=c(16,22),labels=c("Batch 1","Batch 2"))+
  scale_colour_manual(values=c(share="#18786f",total="#744699"),labels=endpoints)+
  scale_y_continuous(breaks=6:1,labels=unname(labels),limits=c(.4,6.6))+
  coord_cartesian(xlim=c(-.025,.56))+
  labs(x="Variance explained in the other batch and chromosome (Q²)",y=NULL,shape="Test batch",colour=NULL)+
  theme_minimal(base_size=11)+theme(legend.position="bottom",strip.text=element_text(face="bold"),
           panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),panel.spacing=grid::unit(2,"lines"))
figure <- (relation / scores)+plot_annotation(
  title="Normal age change predicts the adult 5hmCG share better than the sum",
  subtitle="Each point in the top panels averages 5% of windows. Control pools used for ranking are held out of the adult response.",
  caption=paste("In the lower panels, each test withholds an adult batch and a chromosome. The final three models use both chemical measurements.",
    "The share requires at least 20% classified modification in every pool. It retains 16,658 of 17,635 coding bodies.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=16),plot.subtitle=element_text(size=11),
              plot.caption=element_text(hjust=0,size=10),plot.margin=margin(10,14,12,14)))
ggsave(file.path(figures,"normal_and_early.pdf"),figure,device=cairo_pdf,width=11.6,height=8.5)
cat("Saved",nrow(bands),"group means and the age figure in",figures,"\n")
