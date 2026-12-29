# 38_gene_contacts/section_38u3_activity_figure.R
# Where does the 5hmCG gap narrow, and where does it widen?
# Unit  one adult DNA pool, a paired contrast or a gene in its activity fifth
# Inputs  38u1 two-scale means, fifths, comparisons and shared support
# Outputs  figures/scale_contrast.pdf and tables/synthesis/scale_figure_*.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38u3_activity_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
folder <- "38_gene_contacts/tables/synthesis"
figure <- "38_gene_contacts/figures/scale_contrast.pdf"
levels <- fread(file.path(folder,"contrast_levels.tsv"))
fifths <- fread(file.path(folder,"contrast_fifths.tsv"))
chemistry <- fread(file.path(folder,"contrast_table.tsv"))
groups <- fread(file.path(folder,"contrast_groups.tsv"))
support <- fread(file.path(folder,"contrast_support.tsv"))
pairs <- c("F1","F2","M1","M2")
ink <- "#132F46"
teal <- "#087962"
grey <- "#556D80"
colors <- c(between=ink,within_top=teal)

# 38u3.1  Plot the individual pools before connecting the group means ------
# Between genes, subtract the least acetylated genes from the most.
# Within the top genes, subtract each gene's own less acetylated regions.
averages <- melt(levels, id.vars=c("group","delta"), measure.vars=c("ctrl","mut"),
                 variable.name="condition", value.name="gap")
averages[, x := as.integer(condition)-1L]
averages[, tip := gap + ifelse(group=="between",1.25,-1.25)]
slope_labels <- averages[,.(delta=delta[1], y=mean(gap)+ifelse(group[1]=="between",2.5,-2.5)),by=group]
ids <- c(paste0("C_",pairs),paste0("M_",pairs))
raw <- melt(levels,id.vars="group",measure.vars=ids,variable.name="sample",value.name="gap")
raw[, x := as.integer(startsWith(as.character(sample),"M_")) +
    c(-.115,-.065,.065,.115)[match(sub("^._","",sample),pairs)]]
print(averages)
write_precise(averages,file.path(folder,"scale_figure_means.tsv"))
write_precise(raw,file.path(folder,"scale_figure_pools.tsv"))
write_precise(slope_labels,file.path(folder,"scale_figure_slopes.tsv"))

# 38u3.2  Each dot in the fifth comparison is a mutant-control pair --------
# Keep the mean of the four pairs, a nominal 95% t interval over them and
# the number of genes in each fifth. Widths reflect uncertainty over pools.
contrasts <- melt(fifths,id.vars="fifth",measure.vars=pairs,variable.name="pool",value.name="change")
contrasts[, x := fifth + c(-.14,-.077,.077,.14)[match(pool,pairs)]]
contrasts[, color := ifelse(fifth==5L,teal,grey)]
fifths[, color := ifelse(fifth==5L,teal,grey)]
fifths[, label := ifelse(abs(mean)>.005,sprintf("%+.2f",mean),"<0.01")]
fifths[, tip := pmax(pool_hi,F1,F2,M1,M2)+.17]
print(fifths[,.(fifth,genes,mean,pool_lo,pool_hi,label)])
write_precise(contrasts,file.path(folder,"scale_figure_pairs.tsv"))
write_precise(fifths,file.path(folder,"scale_figure_fifths.tsv"))

# 38u3.3  Show absolute changes at either end and the difference -----------
# Positive means that the mutant-control change is larger in the higher
# local fifth. This does not require a positive value at either end.
chemistry[, label := c(T="Total modified CG",H="5hmCG",F="5hmCG share")[mark]]
chemistry[, colour := c(T="#155C95",H=ink,F="#903F73")[mark]]
chemistry[, ratio := sprintf("%d / %d",positive,genes)]
chemistry[, position := 4L - match(mark,c("T","H","F"))]
print(chemistry[,.(label,low,high,gap,ratio)])
write_precise(chemistry,file.path(folder,"scale_figure_table.tsv"))

# 38u3.4  Separate the level, contrast and local chemistry panels ----------
style <- theme_minimal(base_size=11) + theme(
    panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
    plot.title=element_text(face="bold",colour=ink,size=12),
    plot.subtitle=element_text(colour=grey,size=10,margin=margin(b=8)),
    legend.position="bottom", legend.title=element_blank(), axis.title.x=element_blank(),
    plot.margin=margin(8,12,8,10))
labels <- c("Between genes","Within top genes")
levels_plot <- ggplot(averages,aes(x,gap,colour=group,group=group)) +
    geom_line(linewidth=.75) +
    geom_point(aes(shape=group),size=3) +
    geom_point(data=raw,shape=1,size=1.9,stroke=.75,show.legend=FALSE) +
    geom_text(aes(y=tip,label=sprintf("%.2f",gap)),fontface="bold",size=3.2,show.legend=FALSE) +
    geom_label(data=slope_labels,aes(x=.5,y=y,label=sprintf("%+.2f points",delta)),
               fontface="bold",linewidth=0,size=3.3,show.legend=FALSE) +
    scale_colour_manual(values=colors,labels=labels) +
    scale_shape_manual(values=c(between=16,within_top=15),labels=labels) +
    scale_x_continuous(breaks=0:1,labels=c("Adult control","Adult mutant"),limits=c(-.34,1.34)) +
    scale_y_continuous(breaks=seq(0,20,5),limits=c(0,20)) +
    labs(title="A    The same DNA at two scales",
         subtitle="High minus low normal P20 H3K27ac, 584 genes per extreme fifth",
         y="5hmCG gap (percentage points)") + style
fifths_plot <- ggplot(fifths,aes(fifth,mean,colour=color)) +
    geom_hline(yintercept=0,colour="#91AAB6") +
    geom_errorbar(aes(ymin=pool_lo,ymax=pool_hi),width=.16,linewidth=.6) +
    geom_point(shape=15,size=3) +
    geom_point(data=contrasts,aes(x,change),shape=1,stroke=.75,size=2) +
    geom_text(aes(y=tip,label=label),size=3.3,fontface="bold") +
    scale_colour_identity() +
    scale_x_continuous(breaks=1:5,labels=c("Lowest","2","3","4","Highest"),limits=c(.46,5.54)) +
    scale_y_continuous(breaks=seq(-.5,2,.5),limits=c(-.5,2.55)) +
    labs(title="B    Where does the local gap widen?",
         subtitle="Fifths of mean H3K27ac across 2,922 genes",
         y="Change in the 5hmCG gap (points)") + style
table <- ggplot(chemistry,aes(y=position,colour=colour)) +
    geom_hline(yintercept=3.6,colour="#C9DFE8") +
    annotate("text",x=c(0,.39,.59,.77,.94),y=4.1,
             label=c("Mutant minus control (points)","Lower H3K27ac","Higher H3K27ac","High minus low","Genes positive"),
             hjust=c(0,.5,.5,.5,.5),fontface="bold",colour=grey,size=3.7) +
    geom_text(aes(x=0,label=label),hjust=0,fontface="bold",size=3.8) +
    geom_text(aes(x=.39,label=sprintf("%+.2f",low)),size=3.8) +
    geom_text(aes(x=.59,label=sprintf("%+.2f",high)),size=3.8) +
    geom_text(aes(x=.77,label=sprintf("%+.2f",gap)),fontface="bold",size=3.8) +
    geom_text(aes(x=.94,label=ratio),size=3.8) +
    scale_colour_identity() + coord_cartesian(xlim=c(0,1.02),ylim=c(.5,4.7),expand=FALSE) +
    labs(title="C    Inside the top 584 genes, higher-activity regions lose less 5hmCG despite a larger fall in its share") +
    theme_void(base_size=11) + theme(plot.title=element_text(colour=ink,size=12,face="bold"),
                                     plot.margin=margin(12,12,8,10))
note <- support[width==.1 & match=="weighted"]
caption <- sprintf(paste0("A    Open circles show individual pools. B    Open circles show four paired changes. ",
    "Bars show 95%% t intervals across those changes.\n",
    "C    Genes have equal weight. Requiring comparable activity at both local extremes retains %d top genes ",
    "and %d others at width 0.1.\n",
    "      After matching, the difference in local widening is %+.2f points [%.2f, %+.2f]. ",
    "The data cannot distinguish a separate effect of being in the top group."),
    note$top_n,note$other_n,note$adult,note$adult_lo,note$adult_hi)
page <- ((levels_plot | fifths_plot) / table) + plot_layout(heights=c(2,1)) +
    plot_annotation(title="Bap1 loss narrows the 5hmCG gap between genes",
       subtitle="The gap widens between positions inside the most acetylated genes. Both comparisons use normal P20 granule H3K27ac.",
       caption=caption,theme=theme(plot.title=element_text(face="bold",size=17,colour=ink),
           plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9.4,lineheight=1.4),
           plot.margin=margin(15,19,15,19),plot.background=element_rect(fill="white",colour=NA)))
ggsave(figure,page,width=12.65,height=8.2,device=grDevices::cairo_pdf)
cat("Saved",figure,"and the three source panels in",folder,"\n")
