# 29_gene_timing/section_29gt15_gene_figure.R
# Do genes with a smaller H3K27me3 increase at the summit lose more nuclear RNA?
# Unit    one library, upper- or lower-quarter gene, or 701-gene contrast
# Inputs  29gt14 figure data and matching model labels
# Outputs 29_gene_timing/figures/ gene_effects.pdf, gene_effects.png and gene_effects_initial.pdf
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt15_gene_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
tables <- "29_gene_timing/tables"
out <- "29_gene_timing/figures"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
prefix <- file.path(tables,"gene_figure_")
samples <- fread(paste0(prefix,"libraries.tsv"))
means <- fread(paste0(prefix,"means.tsv"))
adjusted <- fread(paste0(prefix,"adjusted.tsv"))
genes <- fread(paste0(prefix,"scatter.tsv"))
positions <- fread(paste0(prefix,"positions.tsv"))
matching <- fread(paste0(prefix,"matching.tsv"),colClasses=list(character=c("first_label","label")))
ink <- "#182F43"
quiet <- "#506375"
blue <- "#176C7C"
plum <- "#872E59"
brown <- "#99501E"
palette <- c(p12=blue,adult=plum)
arms <- c(local=plum,tss=blue,interior=brown)
arm_labels <- c("Summit","Gene start","Other interior")
adjustments <- c("Local match","Add early RNA","+ Gene start H3K27me3","+ Gene start H3K27ac",
                  "+ Gene start panel","+ Interior panel","+ Both panels")
style <- theme_minimal(base_size=11) +
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),axis.title=element_text(size=10),
        plot.title=element_text(size=13,face="bold",margin=margin(b=4)),
        plot.subtitle=element_text(size=10,colour=quiet,margin=margin(b=9)),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#DFE8EB",linewidth=.35),
        plot.margin=margin(10,15,10,15),plot.title.position="plot",legend.title=element_blank(),
        legend.position="bottom",legend.text=element_text(size=9))

# 29gt15.1  Place the adjusted genotype difference above the sample values ----
# The plotted dots are gene-group differences in one RNA library.
# Their horizontal lines are means before adjusting the model.
a <- ggplot(samples,aes(x,difference,colour=stage)) +
  geom_hline(yintercept=0,colour=quiet,linewidth=.35) +
  geom_segment(data=means,aes(x=center-.27,xend=center+.27,y=mean,yend=mean),linewidth=.6) +
  geom_point(aes(shape=sex,fill=ifelse(condition=="ctrl","white",palette[stage])),size=3,stroke=.9) +
  geom_text(data=adjusted,aes(y=.075,label=label),size=3.6,fontface="bold") +
  scale_colour_manual(values=palette,guide="none") +
  scale_fill_identity() +
  scale_shape_manual(values=c(male=24,female=21),limits=c("male","female"),labels=c("Male","Female")) +
  scale_x_continuous(limits=c(-.48,3.92),breaks=c(0,1,2.45,3.45),expand=c(0,0),
      labels=c("P11–12\ncontrol","P11–12\nmutant","Adult\ncontrol","Adult\nmutant")) +
  scale_y_continuous(limits=c(-.43,.11),expand=c(0,0)) +
  labs(title="A     The RNA difference widens with age",
    subtitle="Upper minus lower H3K36me2 quarter in each library.",
    x=NULL,y="Difference in mean log2(normalized count + 1)") +
  style + theme(panel.grid.major.x=element_blank())

# 29gt15.2  Show individual genes before interpreting the fitted contrast ----
scatter <- ggplot(genes,aes(local_K27,log2_adult_genotype,fill=quarter)) +
  geom_hline(yintercept=0,colour=quiet,linewidth=.35) +
  geom_vline(xintercept=0,colour=quiet,linewidth=.35) +
  geom_point(shape=21,size=2.05,alpha=.77,colour="white",stroke=.22) +
  scale_fill_manual(values=c(lower=blue,upper=plum),limits=c("lower","upper"),
       labels=c("Lower quarter (190)","Upper quarter (190)")) +
  scale_x_continuous(limits=c(-.69,2.6),expand=c(0,0)) +
  scale_y_continuous(limits=c(-2.72,.88),expand=c(0,0)) +
  labs(title="B     The response varies across genes",
       subtitle="One split of the H3K36me2 pairs before matching. Each point is a gene.",
       x="Adult summit H3K27me3 change in log2(1 + signal)",y="Adult nuclear RNA log2 fold change") +
  style + theme(legend.position="inside",legend.direction="vertical",legend.key.height=grid::unit(.42,"cm"),
          legend.background=element_rect(fill="white",colour=NA),panel.grid=element_blank())

# 29gt15.3  Compare the same 701 genes at all three locations ----
location <- ggplot(positions,aes(estimate,y,colour=area,shape=area)) +
  geom_vline(xintercept=0,colour=quiet,linewidth=.4) +
  geom_errorbar(aes(xmin=chr_low,xmax=chr_high),orientation="y",width=.13,linewidth=.55) +
  geom_point(size=2.8) +
  scale_colour_manual(values=arms,limits=names(arms),labels=arm_labels) +
  scale_shape_manual(values=c(16,15,18),limits=names(arms),labels=arm_labels) +
  scale_y_continuous(limits=c(-.55,4.55),breaks=0:4,labels=c("H2A.Z","ATAC","H2AK119ub","H3K27ac","H3K27me3")) +
  scale_x_continuous(limits=c(-1,.43),expand=c(0,0)) +
  labs(title="C     The H3K27me3 gap is largest at the summit",
       subtitle="The same 701 genes contribute at all three locations.",
       x="Adult genotype effect on log2(upper / lower signal)",y=NULL) +
  style + theme(panel.grid.major.y=element_blank())

# 29gt15.4  Compare rematched RNA outcomes against a common starting model ----
# The historical first display used two decimals and placed its
# scatter legend lower. Keep these choices reproducible.
for (initial in c(FALSE,TRUE)) {
  legend <- if (initial) c(.99,.01) else c(.99,.99)
  b <- scatter + theme(legend.position.inside=legend,legend.justification=legend)
  if (initial) matching[,text:=first_label] else matching[,text:=label]
  adjustment <- ggplot(matching,aes(estimate,y)) +
    geom_vline(xintercept=0,colour=quiet,linewidth=.4) +
    geom_errorbar(aes(xmin=chr_low,xmax=chr_high),orientation="y",width=.16,linewidth=.65,colour=blue) +
    geom_point(shape=21,size=3.2,fill=blue,colour="white",stroke=.5) +
    geom_text(aes(label=text),x=if (initial) .053 else .048,colour=ink,hjust=0,size=3.25,fontface="bold") +
    scale_x_continuous(limits=c(-.39,.141),breaks=(-3:1)/10,expand=c(0,0)) +
    scale_y_continuous(limits=c(-.55,6.55),breaks=0:6,labels=rev(adjustments)) +
    labs(title="D     The RNA gap narrows with further matching",
       subtitle="Each + row adds covariates to the early RNA model in 701 genes.",
       x="Upper − lower in adult RNA log2 fold change",y=NULL) +
    style + theme(panel.grid.major.y=element_blank())
  subtitle <- if (initial) "Grouping 760 expressed genes" else "We grouped 760 expressed genes"
  figure <- (a+b)/(location+adjustment) +
    plot_annotation(title="Greater RNA loss can accompany a smaller local H3K27me3 increase",
      subtitle=paste(subtitle,"by adult H3K36me2 change at one active intragenic H2AK119ub gain per gene."),
      caption=paste("Genotype differences are mutant minus control. Matching accounts for H2AK119ub and H3K27ac at the summit.",
        "In A, lines give unadjusted means. Adjusted estimates use age, sex, birth and collection strata across 10 early and 14 adult animals.",
        "Bars in C and D show 95% chromosome intervals conditional on the samples and weights. Each added panel uses all five marks shown in C.",sep="\n"),
      theme=theme(plot.title=element_text(size=18,face="bold",colour=ink),plot.subtitle=element_text(size=12,colour=quiet),
         plot.caption=element_text(size=10,hjust=0,colour=quiet),plot.margin=margin(16,20,13,20)))
  path <- file.path(out,if (initial) "gene_effects_initial" else "gene_effects")
  ggsave(paste0(path,".pdf"),figure,device=cairo_pdf,width=14.9,height=11.2,bg="white")
  if (!initial) ggsave(paste0(path,".png"),figure,width=14.9,height=11.2,dpi=160,bg="white")
  cat("Saved",path,"\n")
}
