# 45_acquisition/section_45p2_age_figure.R
# What happens when normally gaining and losing windows reach similar adult levels?
# Unit: a held-out pool, an adult mutant-control pair or an age-change bin.
# Inputs: 45a library roles, 45c trajectories, 45o calibrated endpoints.
# Outputs: 45_acquisition/figures/age_response.pdf,
# tables/age_figure_{pools,curves,effects}.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45p2_age_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "45_acquisition/tables"
figures <- "45_acquisition/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(2)
read_table <- function(file) data.table::fread(file.path(tables,file),na.strings="NA",data.table=FALSE)
libraries <- read_table("libraries.tsv")
fits <- read_table("calibrated_splits.tsv") %>% filter(model=="quadratic",match=="fine",arm %in% c("gain","loss"))
models <- read_table("calibrated.tsv") %>% filter(model=="quadratic",match=="fine")
support <- read_table("calibrated_support.tsv") %>% filter(model=="quadratic",match=="fine")
effects <- read_table("trajectory.tsv.gz")
molecules <- c("total","mc","hmc")
colors <- c(ctrl="#1d6570",mut="#b54825")
arms <- c(gain="#146e61",loss="#805490")
theme_lab <- theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(),legend.title=element_blank(),legend.position="bottom",
        plot.title=element_text(face="bold",size=11.5),plot.margin=margin(7,8,7,8))

# 1. A pool appears twice when changing the discovery assignment at
# the other age. Display the average of those two evaluations once.
visits <- list()
for (stage in c("P12","adult")) for (gt in c("ctrl","mut")) {
  j <- if (stage=="P12") fits$test_early else fits$test_adult
  study <- libraries[j+1L+4L*(gt=="mut"), ]
  stopifnot(all(study$stage==stage),all(study$condition==if (gt=="mut") "mutant" else "control"))
  block <- fits[paste(molecules,stage,gt,sep="_")]
  names(block) <- molecules
  visits[[paste(stage,gt)]] <- data.frame(stage,genotype=gt,sample=study$sample_id,
    sex=study$sex,batch=study$batch,arm=fits$arm,block,row.names=NULL)
}
points <- bind_rows(visits) %>% group_by(stage,genotype,sample,sex,batch,arm) %>%
  summarise(visits=n(),across(all_of(molecules),mean),.groups="drop")
stopifnot(nrow(points)==32L,all(points$visits==2))
points <- select(points,-visits)
write_precise(points,file.path(tables,"age_figure_pools.tsv"))
means <- points %>% group_by(stage,genotype,arm) %>% summarise(total=mean(total),.groups="drop") %>%
  mutate(measure=paste("total",stage,genotype,sep="_")) %>%
  left_join(select(models,arm,measure,value),by=c("arm","measure"),relationship="one-to-one")
stopifnot(all(abs(means$total-means$value)<1e-7))
print(means)

# 2. Connect group means across cohorts. Horizontal offsets separate
# individual pool observations. No pool was measured at both ages.
plot_trajectory <- function(name,title) {
  x <- points %>% filter(arm==name) %>% group_by(stage,genotype) %>% arrange(sample,.by_group=TRUE) %>%
    mutate(center=if_else(stage=="P12",0,1)+if_else(genotype=="ctrl",-.052,.052),
           position=center+seq(-.035,.035,length.out=4)) %>% ungroup()
  y <- x %>% group_by(center,stage,genotype) %>% summarise(total=mean(total),.groups="drop") %>%
    mutate(x=if_else(stage=="P12",-.20,1.2),y=total+if_else(stage=="P12",0,if_else(genotype=="ctrl",-2,2)))
  ggplot(x,aes(position,total,colour=genotype)) +
    geom_line(data=y,aes(center,total,group=genotype),linewidth=.8) +
    geom_segment(data=y,aes(x=center-.047,xend=center+.047,yend=total),linewidth=1) +
    geom_point(size=2.4) +
    geom_text(data=filter(y,stage=="adult" | genotype=="ctrl"),
      aes(x=x,y=y,label=sprintf("%.1f",total)),show.legend=FALSE,size=3.4,fontface="bold") +
    scale_x_continuous(breaks=0:1,labels=c("P12","Adult"),limits=c(-.34,1.39)) +
    scale_y_continuous(limits=c(15,82),breaks=seq(20,80,10)) +
    scale_colour_manual(values=colors,labels=c("Control","Bap1 mutant")) +
    labs(x=NULL,y="Modified CG (%)",title=title) + theme_lab
}
a <- plot_trajectory("gain","A   Normal gain toward 49% modified CG")
b <- plot_trajectory("loss","B   Normal loss toward 49% modified CG")

# 3. Here the denominator changes to all primary windows. Bin according
# to the screening pools, then use the held-out means as the x coordinates.
groups <- filter(effects,panel=="range",unit=="tiles",other=="")
normal <- filter(groups,measure=="total_normal") %>% select(group,control_change=value)
curves <- groups %>% filter(measure %in% c("total_P12","total_adult")) %>%
  left_join(normal,by="group",relationship="many-to-one") %>%
  mutate(stage=if_else(measure=="total_P12","P12","Adult")) %>% arrange(control_change)
stopifnot(nrow(curves)==28,!anyNA(curves$control_change))
write_precise(curves,file.path(tables,"age_figure_curves.tsv"))
c_plot <- ggplot(curves,aes(control_change,value,colour=stage)) +
  geom_hline(yintercept=0,colour="grey60",linetype=2) + geom_vline(xintercept=0,colour="grey70") +
  geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.65) + geom_line(linewidth=.75) + geom_point(size=2) +
  scale_colour_manual(values=c(Adult=colors[["mut"]],P12="#718392")) +
  labs(x="Age change in held-out controls (points)",y="Mutant − control (points)",
       title="C   Genome-wide response by normal age change") + theme_lab

# 4. Compare the matched sets within adult sex and batch. The total also
# includes modified cytosines for which neither typed label was assigned.
adult <- filter(points,stage=="adult")
pairs <- inner_join(filter(adult,genotype=="mut"),filter(adult,genotype=="ctrl"),
  by=c("arm","sex","batch"),suffix=c("_mut","_ctrl"),relationship="one-to-one")
changes <- bind_rows(lapply(molecules,function(mark) {
  data.frame(group=pairs$arm,mark,sex=pairs$sex,batch=pairs$batch,
      difference=pairs[[paste0(mark,"_mut")]]-pairs[[paste0(mark,"_ctrl")]])
})) %>% group_by(group,mark) %>% arrange(sex,batch,.by_group=TRUE) %>%
  mutate(value=mean(difference),center=match(mark,molecules)+if_else(group=="gain",-.15,.15),
         position=center+seq(-.069,.069,length.out=4)) %>% ungroup()
pair_table <- changes %>% select(group,mark,value,sex,batch,difference) %>%
  tidyr::pivot_wider(names_from=c(sex,batch),names_sep="",values_from=difference)
write_precise(pair_table,file.path(tables,"age_figure_effects.tsv"))
labels <- changes %>% group_by(group,mark,center,value) %>%
  summarise(y=if (first(value)>=0) max(difference)+1 else min(difference)-1,.groups="drop")
d <- ggplot(changes,aes(position,difference,colour=group)) +
  geom_hline(yintercept=0,colour="grey60",linetype=2) +
  geom_segment(data=labels,aes(x=center-.10,xend=center+.10,y=value,yend=value),linewidth=.9) +
  geom_point(size=2.35) +
  geom_text(data=labels,aes(x=center,y=y,label=sprintf("%+.1f",value)),fontface="bold",
            show.legend=FALSE,size=3.25) +
  scale_x_continuous(breaks=1:3,labels=c("Total","5mCG","5hmCG"),limits=c(.48,3.52)) +
  scale_y_continuous(expand=expansion(mult=c(.10,.10))) +
  scale_colour_manual(values=arms,labels=c("Normal gain","Normal loss")) +
  labs(x=NULL,y="Mutant − control (points)",title="D   Adult effects within sex and batch") + theme_lab
sizes <- function(name) paste(format(range(support$matched[support$arm==name]),big.mark=",",trim=TRUE),collapse="–")
caption <- sprintf("A, B and D use %s normal gain and %s normal loss windows per split. Points show pools of three mice or their paired differences.",
                   sizes("gain"),sizes("loss"))
combined <- (a|b)/(c_plot|d) + plot_annotation(
  title="Similar adult DNA levels can conceal different responses to Bap1 loss",
  subtitle="500 bp windows in cerebellar nuclei. Separate controls define the normal direction of change.",
  caption=paste(caption,"C uses all 1,486,012 eligible windows. Intervals vary the chromosome contribution at fixed pools. Changes are in percentage points.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=15.5),plot.caption=element_text(hjust=0,colour="#354655"),
              plot.margin=margin(14,16,12,16)))
ggsave(file.path(figures,"age_response.pdf"),combined,width=11.8,height=8.3,device=cairo_pdf)
cat("Saved age comparison in",figures,"\n")
