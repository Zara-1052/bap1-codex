# 29_normal_reference/section_29no19_age_figure.R
# Which parts of the normal H3K27me1 association are stable across scales and libraries?
# Unit    one 100 kb or longer gene, one independent adult library, or one population-level interval
# Inputs  29no18 saved coordinates, slopes, grouping and plotted estimates
# Outputs 29_normal_reference/figures/ normal_course.pdf and normal_course.png
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no19_age_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
inputs <- "29_normal_reference/tables"
out <- "29_normal_reference/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- fread(file.path(inputs,"age_decile_assignment.tsv.gz"),dec=".")
deciles <- fread(file.path(inputs,"normal_plot_deciles.tsv"),dec=".")
labels <- fread(file.path(inputs,"age_panel_labels.tsv"),dec=".")
samples <- fread(file.path(inputs,"library_coordinates.tsv"),dec=".")
estimates <- fread(file.path(inputs,"interval_coordinates.tsv"),dec=".")
terms <- c("age","age_at_fixed_adult")
colors <- c(age="#1B6D80",age_at_fixed_adult="#86345F")
term_names <- c("P94 minus P12","At fixed P94")
ink <- "#17293B"
gold <- "#B9561E"
quiet <- "#46586C"
style <- theme_minimal(base_size=11.5,base_family="DejaVu Sans")+
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),
        panel.grid.minor=element_blank(),panel.grid.major=element_blank(),plot.title.position="plot",
        plot.title=element_text(face="bold",size=13.5),plot.subtitle=element_text(colour=quiet,size=10.7,
           margin=margin(b=10)),legend.title=element_blank(),legend.position="top",
        plot.margin=margin(12,17,12,15),legend.margin=margin(0,0,6,0),axis.line=element_line(colour="#9DAEB8",linewidth=.3))

# 29no19.1  Compare raw and residual changes on the same genes ----
# Means within each of ten x groups are overlaid on the
# individual values. The regression slope uses all genes.
scatter <- function(field,title,description,suffix) {
  data <- genes[term==field]
  profile <- deciles[term==field][order(decile)]
  value <- labels[term==field]
  annotation <- sprintf("Slope %+.2f   ·   r = %+.2f",value$slope,value$r)
  ggplot(data,aes(x,y))+
    geom_hline(yintercept=0,colour="#8297A8",linewidth=.36)+
    geom_vline(xintercept=0,colour="#8297A8",linewidth=.36)+
    geom_point(colour=colors[[field]],alpha=.36,size=1.55,shape=16)+
    geom_line(data=profile,colour=gold,linewidth=.75)+
    geom_point(data=profile,fill=gold,colour="white",shape=21,stroke=.48,size=2.9)+
    annotate("label",x=Inf,y=Inf,label=annotation,hjust=1.05,vjust=1.2,family="DejaVu Sans",
          colour=ink,fill="white",alpha=.9,linewidth=0,fontface="bold",size=3.7)+
    scale_x_continuous(expand=expansion(mult=.065))+
    scale_y_continuous(expand=expansion(mult=.11))+
    labs(title=title,subtitle=description,x=paste0("Normal P94 minus P12",suffix),
         y=paste0("Adult mutant minus control",suffix))+style
}
a <- scatter("age","A   Normal age change in 1,471 expressed long genes",
       "Each point is one gene ≥100 kb. Orange connects the decile means.","")
b <- scatter("age_at_fixed_adult","B   The same genes at a fixed mature level",
       "Both axes remove the linear association with normal P94 signal.","   ·   residual")

# 29no19.2  Distinguish sample age and genotype at a fixed slope origin ----
means <- unique(samples[,.(term,condition,x_group,group_mean)])
c_panel <- ggplot(samples,aes(x,shown))+
  geom_hline(yintercept=0,linetype=2,colour=quiet,linewidth=.4)+
  geom_segment(data=means,aes(x=x_group-.33,xend=x_group+.33,y=group_mean,yend=group_mean),
       colour=ink,linewidth=.85)+
  geom_point(aes(fill=term,shape=age),size=3.8,stroke=.4,colour="white")+
  scale_fill_manual(values=colors,guide="none")+
  scale_shape_manual(values=c(P63=21,P78=22),guide=guide_legend(override.aes=list(fill=quiet)))+
  scale_x_continuous(limits=c(-.65,4.45),breaks=c(0,1,2.8,3.8),
        labels=c("Control","Mutant","Control","Mutant"),expand=expansion())+
  scale_y_continuous(expand=expansion(mult=.15))+
  annotate("text",x=.5,y=-Inf,label=term_names[1L],vjust=3.6,fontface="bold",size=3.7,colour=colors[[1L]],family="DejaVu Sans")+
  annotate("text",x=3.3,y=-Inf,label=term_names[2L],vjust=3.6,fontface="bold",size=3.7,colour=colors[[2L]],family="DejaVu Sans")+
  coord_cartesian(clip="off")+
  labs(title="C   Individual H3K27me1 libraries",
       subtitle="Each point is a slope across the long genes. Bars show group means.",
       x=NULL,y="Slope relative to control mean")+style+
  theme(plot.margin=margin(12,17,34,15))

# 29no19.3  Show library intervals separately from the chromosome check ----
# The denominator label is the number of observations. Blocks
# share information within genes, unlike separate genes.
units <- c("all","short","long","interior","sites")
unit_labels <- c("All coding genes","Expressed <100 kb","Expressed ≥100 kb",
                 "Internal 25 kb blocks","Active H2AK119ub gains")
numbers <- estimates$n[match(units,estimates$population)]
axis_labels <- paste0(unit_labels,"\n",format(numbers,trim=TRUE,big.mark=","))
d_panel <- ggplot(estimates,aes(estimate,y,colour=term))+
  geom_hline(yintercept=.5+0:3,colour="#DAE4ED",linewidth=.35)+
  geom_vline(xintercept=0,colour=quiet,linewidth=.5)+
  geom_segment(aes(x=low,xend=high,yend=y),linewidth=.95,lineend="round")+
  geom_point(size=2.9)+
  scale_colour_manual(values=colors,breaks=terms,labels=term_names)+
  scale_y_continuous(breaks=4:0,labels=axis_labels,limits=c(-.5,4.5),expand=expansion())+
  labs(title="D   Effects at different genomic scales",
       subtitle="Intervals use four controls and four mutants.",
       x="Difference in slopes   ·   mutant minus control",y=NULL)+style+
  theme(axis.line.y=element_blank())
caption <- paste("Both panels at the top use log₂ densities. Normal P12 and P94 each have two male libraries.",
    "D shows 95% library intervals conditional on the normal profile. Blocks are centered within 1,451 genes.",
    "Active sites use 4,001 bp windows around adult H2AK119ub gains.",sep="\n")
figure <- ((a+b)/(c_panel+d_panel))+
   plot_annotation(title="H3K27me1 in the developing cerebellum and after Bap1 loss",
       subtitle="The normal age and adult genotype contrasts use separate sets of mice.",caption=caption,
       theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(colour=ink,face="bold",size=18),
           plot.subtitle=element_text(colour=quiet,size=12),plot.caption=element_text(hjust=0,colour=quiet,size=10.4),
           plot.margin=margin(17,20,16,20)))
ggsave(file.path(out,"normal_course.pdf"),figure,width=14.6,height=11.4,bg="white",device=cairo_pdf)
ggsave(file.path(out,"normal_course.png"),figure,width=14.6,height=11.4,bg="white",dpi=160)
cat("Saved both versions of the normal age plot in",out,"\n")
