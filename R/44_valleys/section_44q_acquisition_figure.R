# 44_valleys/section_44q_acquisition_figure.R
# Where do Bap1 mutants acquire less DNA modification than controls?
# Unit: a control-defined summit group across the four assignments.
# Inputs: 44g developmental fates, 44k matched groups, 44o cortical comparisons.
# Outputs: 44_valleys/figures/acquisition.pdf and tables/panel_data.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44q_acquisition_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "44_valleys/tables"
figures <- "44_valleys/figures"
dir.create(figures,showWarnings=FALSE)
read_input <- function(name) data.table::fread(file.path(tables,paste0(name,".tsv.gz")),
                                           na.strings="NA",data.table=FALSE)
groups <- c("R_gain","R_below")
labels <- c("RING1B gain","Below cutoff")
studies <- c("lab_effect","Li_delta","Gu_a1","Gu_dN","Gu_a2")
models <- c("observed","DNA","DNA_state","DNA_Ub","all_changes")
group_colors <- c(R_gain="#904278",R_below="#37618c")
colors <- c(Control="#18608a","Bap1 mutant"="#b7462f")
ink <- "#1b293a"
style <- theme_minimal(base_size=11.5)+theme(panel.grid.minor=element_blank(),
   plot.title=element_text(size=12,face="bold",colour=ink),legend.title=element_blank(),
   legend.position="bottom",legend.margin=margin(0,0,0,0),axis.title=element_text(size=10.5),
   plot.margin=margin(8,12,8,7))

# 1. The selected central base is inside a low region at P12 and
# outside at the adult age. Use the held-out groups for all estimates.
ages <- read_input("fate") %>% filter(panel=="ring",group %in% groups,cut==30,
  category=="absolute",state=="early_only",measure %in% paste0("core_total_",
  c("P12_ctrl","P12_mut","adult_ctrl","adult_mut"))) %>% mutate(figure="A-B")
matched <- read_input("conditional") %>% filter(panel=="ring",subset=="early_only",
  cut==30,measure=="core_total_adult") %>% mutate(figure="C")
cortex <- read_input("external_P39Gu") %>% filter(panel=="ring",group %in% groups,
  state=="early_only",category=="group",window=="core",measure %in% studies) %>% mutate(figure="D")
stopifnot(nrow(ages)==8L,nrow(cortex)==10L,nrow(matched)==8L)
source_data <- bind_rows(ages,matched,cortex)
source_data$reference[source_data$reference==""] <- NA_character_
write_precise(source_data,file.path(tables,"panel_data.tsv"))
print(ages[c("group","measure","n_min","n_max","value","lo","hi")])

# 2. Display percentages by age alongside the control comparison.
# The horizontal displacement separates points within each age.
plot_ages <- function(name,letter) {
  x <- ages %>% filter(group==name) %>%
    mutate(age=as.numeric(grepl("adult",measure)),mutant=endsWith(measure,"mut"),
           genotype=names(colors)[1L+mutant],position=age+.036*ifelse(mutant,1,-1),
           offset=ifelse(age==0,ifelse(mutant,3.6,-3.4),ifelse(mutant,-2.7,2.7)))
  title <- sprintf("%s   %s    ·    %d–%d sites",letter,labels[match(name,groups)],x$n_min[1],x$n_max[1])
  ggplot(x,aes(position,value,colour=genotype))+
    geom_line(aes(group=genotype),linewidth=.8)+geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.65)+
    geom_point(size=2.8)+geom_text(aes(x=position+ifelse(age==0,-.075,.065),
      y=value+offset,label=sprintf("%.1f",value),hjust=1-age),size=3.4,fontface="bold")+
    scale_colour_manual(values=colors,breaks=names(colors))+
    scale_x_continuous(breaks=0:1,labels=c("P12","Adult"))+
    coord_cartesian(xlim=c(-.41,1.43),ylim=c(0,48),expand=FALSE)+
    labs(title=title,x=NULL,y="Total modified CG (%)")+style
}
a <- plot_ages("R_gain","A")
b <- plot_ages("R_below","B")

# 3. Keep all eight fits in the data table. The historical panel used
# five, comparing each contrast on that model's region of common support.
selected <- matched %>% filter(model %in% models) %>% mutate(y=1L-match(model,models))
c_plot <- ggplot(selected,aes(delta,y,colour=model=="DNA_Ub"))+
  geom_vline(xintercept=0,linetype=2,colour="#788896")+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.7)+geom_point(size=2.9)+
  geom_text(aes(x=.5,label=sprintf("%.1f",delta)),hjust=0,size=3.5)+
  scale_colour_manual(values=c(ink,group_colors[[1]]),guide="none")+
  scale_y_continuous(breaks=0:-4,labels=c("Observed","Control DNA","Add chromatin",
                      "Add H2AK119ub","Add other changes"))+
  scale_x_continuous(breaks=seq(-12,0,3))+
  coord_cartesian(xlim=c(-14,3.2),ylim=c(-4.6,.56),expand=FALSE)+
  labs(title="C   After matching the sites",y=NULL,
       x="Difference in adult Bap1 effect (points)\nRING1B gain minus below cutoff")+style

# 4. Restrict the cerebellar effect in D to dyads measured in every
# displayed sample. This changes the denominator relative to A and B.
cortex$x <- match(cortex$measure,studies)-1+.105*ifelse(cortex$group=="R_gain",-1,1)
d <- ggplot(cortex,aes(x,value,colour=group))+
  geom_hline(yintercept=0,colour="#788896",linetype=2)+
  geom_vline(xintercept=c(.5,1.5),colour="#c7ced4")+
  geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.75)+geom_point(size=2.7)+
  annotate("text",x=c(0,1,3),y=5.7,label=c("Lab","Li","Gu et al."),colour="#526678",size=3.4)+
  scale_x_continuous(breaks=0:4,labels=c("Bap1","Dnmt3a","3a1","3a1 ΔN","3a2"))+
  scale_y_continuous(breaks=seq(-30,0,10))+
  scale_colour_manual(values=group_colors,breaks=groups,labels=labels)+
  coord_cartesian(xlim=c(-.6,4.62),ylim=c(-44,9),expand=FALSE)+
  labs(title="D   Sensitivity at the same CpGs",x=NULL,y="Mutant − control (points)")+style
counts <- cortex %>% filter(measure=="lab_effect") %>% arrange(match(group,groups))
ranges <- paste0(counts$n_min,"–",counts$n_max)
caption <- paste0("A–C use two pools per age and genotype in each split. Separate controls define the sites. Below cutoff means no RING1B change at FDR 0.05.\n",
   "C compares sites at similar starting levels and normal gains under the indicated adjustments. All bars are 95% chromosome intervals.\n",
   "D compares ",ranges[1]," RING1B gains and ",ranges[2]," other sites. Li measured P39 cortical excitatory neurons, Gu measured P21 cortical nuclei.\n",
   "Each cortical group has two libraries. ΔN denotes loss of the DNMT3A1 N-terminal region.")
plot <- ((a | b)/(c_plot | d)) + plot_annotation(
  title="RING1B gains mark sites where Bap1 mutants acquire less DNA modification",
  subtitle="In controls, the summit lies inside a low-modification region at P12 and outside it in adults    /    401 bp windows",
  caption=caption,theme=theme(plot.title=element_text(size=15,face="bold",colour=ink),
    plot.subtitle=element_text(size=10.5,colour="#526678"),
    plot.caption=element_text(hjust=0,size=9.2,lineheight=1.22,colour=ink)))
ggsave(file.path(figures,"acquisition.pdf"),plot,width=11.7,height=8.95,device=cairo_pdf)
cat(caption,"\nSaved acquisition.pdf in",figures,"\n")
