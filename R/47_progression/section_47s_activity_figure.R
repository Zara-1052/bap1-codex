# 47_progression/section_47s_activity_figure.R
# How do the adult DNA outcomes vary across the early responder genes?
# Unit: a gene for counts and an observed DNA pool for model intervals.
# Inputs: 47m assignments, 47o DNA, 47p comparison means and intervals.
# Outputs: 47_progression/tables/quintile_{effects,libraries}.tsv,
# adult_quintile_pairs.tsv and activity_plot.rds, figures/acetylation_outcomes.pdf
# Working directory: research/R
# Rscript 47_progression/section_47s_activity_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
source("shared/decimal_input.R")
source("47_progression/pool_uncertainty.R")
tables <- "47_progression/tables"
figures <- "47_progression/figures"
dir.create(figures,showWarnings=FALSE)
data.table::setDTthreads(1L)
metric_labels <- c(mc="5mCG",hmc="5hmCG",total="Assigned sum")
colors <- c(mc="#a94e2d",hmc="#19648a",total="#694c8b")
ranks <- c(P20="P20 gene",P20inner="P20 middle 60%",P21ratio="P21 gene / input",
           P7ratio="P7 gene / input",P21input="P21 input alone")
pools <- read.delim(file.path(tables,"pools.tsv"))
assignments <- tsv_decimal(file.path(tables,"switch_quintile_ids.tsv.gz")) %>% filter(population=="P12_both")
dna <- readRDS(file.path(tables,"matched_dna.rds"))
genes <- readRDS(file.path(tables,"rankings.rds")) %>% filter(early_class) %>%
  inner_join(assignments[c("id","group")],by="id",relationship="one-to-one")
index <- match(genes$id,dna$id)
stopifnot(!anyNA(index),nrow(genes)==nrow(assignments),length(unique(genes$group))==5)

# 1. Recompute the per-pool means across genes within each fixed fifth.
# A stage-specific interval uses the eight pool means and their design
# from 47p. The first row of the plot shows measured adult means only.
samples <- estimates <- list()
for (group in 1:5) for (metric in names(colors)) {
  selected <- genes$group==group
  percent <- colMeans(dna$measurements[[metric]][index[selected],,drop=FALSE])
  samples[[paste(group,metric)]] <- data.frame(pools,metric,group,percent=unname(percent))
  for (stage in c("P12","adult")) {
    i <- pools$stage==stage
    fit <- pool_interval(percent[i],pools[i,])
    target <- mean(genes[[paste0(stage,"_",metric,"_common")]][selected])
    stopifnot(abs(fit$delta-target)<1e-6)
    estimates[[paste(group,metric,stage)]] <- data.frame(group,n=sum(selected),stage,metric,fit)
  }
}
effects <- bind_rows(estimates)
libraries <- bind_rows(samples)
print(filter(effects,stage=="adult",metric=="hmc"))
write_precise(effects,file.path(tables,"quintile_effects.tsv"),10)
write_precise(libraries,file.path(tables,"quintile_libraries.tsv"),10)

# 2. A gene can fail the two adult q-value cutoffs, or have two
# changes of the same sign. Show both possibilities as other. Give
# small segments their own number outside the bar.
counts <- tsv_decimal(file.path(tables,"switch_quintiles.tsv.gz")) %>%
  filter(population=="P12_both",marker=="d14") %>% arrange(group)
stopifnot(all(counts$n==tabulate(genes$group)),sum(counts$switch)==sum(genes$adult_switch),
          sum(counts$persist)==sum(genes$adult_persist))
segments <- counts %>% transmute(group,n,retained=persist,other=n-persist-switch,reversed=switch) %>%
  tidyr::pivot_longer(retained:reversed,names_to="outcome",values_to="genes") %>%
  group_by(group) %>% mutate(top=cumsum(genes/n),base=top-genes/n,
    position=case_when(genes<18 & outcome=="reversed" ~ 1.046,
                       genes<18 & outcome=="retained" ~ -.046,TRUE ~ (top+base)/2),
    light=genes>=18 & outcome!="other") %>% ungroup()
fifths <- c("Lowest","2","3","4","Highest")
style <- theme_minimal(base_size=10.5)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=12,margin=margin(b=9)),
  legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=9),
  plot.margin=margin(7,10,8,8))
a <- ggplot(segments)+
  geom_rect(aes(xmin=group-.385,xmax=group+.385,ymin=base,ymax=top,fill=outcome))+
  geom_text(aes(group,position,label=genes,colour=light),size=3.1,fontface="bold",show.legend=FALSE)+
  scale_colour_manual(values=c("FALSE"="#213449","TRUE"="white"))+
  scale_fill_manual(values=c(retained="#226f62",other="#e2eaf0",reversed="#67458f"),
      breaks=c("retained","other","reversed"),labels=c("Both retained","Other or below cutoff","Both reversed"))+
  scale_x_continuous(breaks=1:5,labels=paste0(fifths,"\n",counts$n))+
  scale_y_continuous(breaks=seq(0,1,.25),labels=scales::label_percent(accuracy=1),limits=c(-.08,1.08))+
  labs(title="A    Adult calls at the same genes",x="P20 H3K27ac fifth and number of genes",y="Share of genes")+
  style+theme(panel.grid.major.x=element_blank())

# 3. Plot all eligible adult estimates without the adult q-value filter.
b_data <- effects %>% filter(stage=="adult") %>% mutate(x=group+.12*(match(metric,names(colors))-2))
stopifnot(all(b_data$lo>= -2.05 & b_data$hi<=1.9))
b <- ggplot(b_data,aes(x,delta,color=metric))+
  geom_hline(yintercept=0,colour="grey50",linewidth=.4)+geom_line(linewidth=.65)+
  geom_errorbar(aes(ymin=lo,ymax=hi),width=.08,linewidth=.55)+geom_point(size=2.4)+
  scale_colour_manual(values=colors,breaks=names(colors),labels=metric_labels)+
  scale_x_continuous(breaks=1:5,labels=fifths)+coord_cartesian(ylim=c(-2.05,1.9))+
  labs(title="B    Adult differences across all five groups",x="P20 H3K27ac fifth",
       y="Mutant − control (points)")+style

# 4. In the 47p exchange, difference means high minus low within a
# single library. Now subtract the corresponding control difference
# from each mutant difference within adult sex and batch.
sample <- tsv_decimal(file.path(tables,"second_study_libraries.tsv.gz")) %>%
  filter(population=="early_calls",stage=="adult",reference=="P20",metric %in% names(colors))
pairs <- sample %>% dplyr::select(metric,batch,sex,condition,difference) %>%
  tidyr::pivot_wider(names_from=condition,values_from=difference) %>%
  transmute(metric,batch,sex,contrast=mutant-control) %>% arrange(match(metric,names(colors)),batch,sex)
tests <- tsv_decimal(file.path(tables,"second_study_effects.tsv")) %>%
  filter(population=="early_calls",age=="adult",side=="difference")
for (key in names(colors)) {
  estimate <- tests$delta[tests$reference=="P20" & tests$metric==key]
  stopifnot(abs(mean(pairs$contrast[pairs$metric==key])-estimate)<1e-6)
}
print(pairs)
write_precise(pairs,file.path(tables,"adult_quintile_pairs.tsv"))
c_data <- pairs %>% mutate(x=2*(batch-1)+if_else(sex=="female",1,2)+.15*(match(metric,names(colors))-2))
stopifnot(all(between(c_data$contrast,-3,3.4)))
c_plot <- ggplot(c_data,aes(x,contrast,color=metric))+
  geom_hline(yintercept=0,colour="grey50",linewidth=.4)+geom_point(size=3)+
  scale_colour_manual(values=colors,breaks=names(colors),labels=metric_labels)+
  scale_x_continuous(breaks=1:4,labels=c("F · 1","M · 1","F · 2","M · 2"))+
  coord_cartesian(ylim=c(-3,3.4),xlim=c(.55,4.45))+
  labs(title="C    Adult effects within each sex and batch",x="Sex and adult batch of the two pools",
       y="High − low effects (points)")+style

# 5. Rank the same genes by five references. Only the label in the
# first row uses the complete P20 body. P21 input alone is a control.
d_data <- tests %>% filter(metric %in% c("mc","hmc"),reference %in% names(ranks)) %>%
  mutate(y=6-match(reference,names(ranks))+if_else(metric=="mc",.11,-.11))
stopifnot(all(d_data$lo>= -2.9 & d_data$hi<=3.25))
d <- ggplot(d_data,aes(delta,y,color=metric))+
  geom_vline(xintercept=0,colour="grey50",linetype=2)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.7)+geom_point(size=2.4)+
  scale_y_continuous(breaks=5:1,labels=unname(ranks))+
  scale_colour_manual(values=colors,labels=metric_labels)+coord_cartesian(xlim=c(-2.9,3.25))+
  labs(title="D    Five rankings of the same genes",x="High − low adult effects (points)",y=NULL)+style
saveRDS(list(a=segments,b=b_data,c=c_data,d=d_data),file.path(tables,"activity_plot.rds"))
figure <- (a+b)/(c_plot+d)+plot_annotation(
  title="Normal acetylation separates two adult DNA responses",
  subtitle="1,221 genes with lower 5mCG and higher 5hmCG at P12, grouped by normal granule-cell H3K27ac.",
  caption=paste("A uses q < 0.05 for both forms. B–D use common CpGs. Intervals in B and D use four adult DNA pools per genotype.",
                "P20 comes from Zhao et al. P21 granule cells and P7 precursors come from Laas et al. The same Bap1 cohorts enter each comparison.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=16),plot.subtitle=element_text(size=11),
    plot.caption=element_text(hjust=0,size=9.5),plot.margin=margin(12,14,12,14)))
ggsave(file.path(figures,"acetylation_outcomes.pdf"),figure,device=cairo_pdf,width=12.2,height=9.2)
cat("Saved all four panels and their plotting data in",figures,"and",tables,"\n")
