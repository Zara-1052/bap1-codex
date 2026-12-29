# 33_compartments/section_33c4_manuscript_halves.R
# What did exchanging the 4G labels do to the original split violins?
# Unit  one control PC1 value per significant 25 kb bin and one side per direction
# Inputs  33c3 historical and corrected points and their 100-position Gaussian densities
# Outputs  tables/half_violin_{curves,labels}.tsv and figures/4G_split.pdf
# Working directory  research/R. Rscript 33_compartments/section_33c4_manuscript_halves.R

suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
figure <- "33_compartments/figures/4G_split.pdf"
curve <- fread(file.path(out,"direction_plot_density.tsv"))
panel <- fread(file.path(out,"direction_plot_points.tsv"))
colours <- c(gain="#c0392b",loss="#2166ac")
width <- .82
median_length <- .33
ages <- c("P13","adult")
labels <- c(historical="Earlier figure with reversed labels",corrected="Corrected mutant direction")

# 33c4.1  Recover the number of bins and the line on each side
# The left side was labeled up in the mutant. Before correction those
# bins had negative mean Fold. Their labels exchange without changing
# the measurements. Keep a copy of each individual bin to test this.
before <- panel[version=="historical"]
after <- panel[version=="corrected"]
cases <- merge(before,after,by=c("timepoint","chrom","start"),suffixes=c("_old","_new"))
bad <- cases[group_old==group_new | PC1_ctrl_old!=PC1_ctrl_new]
if (nrow(bad)) { print(bad[1]); stop("Expected the same PC1 in the other direction") }
stopifnot(nrow(cases)==nrow(before),nrow(before)==nrow(after))
cat(nrow(cases),"bins moved across the midline.\n")
stats <- panel[,.(n=.N,median_pc1=median(PC1_ctrl)),by=.(version,timepoint,group)]
stats[,center := match(timepoint,ages)-1L]
stats[,side := fifelse(group=="gain",-1L,1L)]
stats[,end := center+side*median_length]
stats[,fill := colours[group]]
stats[,text := sprintf("%s %s",fifelse(group=="gain","up","down"),format(n,big.mark=",",trim=TRUE))]
print(stats)
write_precise(stats,file.path(out,"half_violin_labels.tsv"))

# 33c4.2  Clip a full violin to one side of the axis at its age
# The previous audit showed four separate violins. In the original
# manuscript the two per age share a center. Peak width again describes
# shape and carries no information about the number of bins.
curve[,center := match(timepoint,ages)-1L]
curve[,vertex := seq_len(.N),by=.(version,timepoint,group)]
stopifnot(all(curve[, .N,by=.(version,timepoint,group)]$N==200L))
curve[,radius := width/2*density/max(density),by=.(version,timepoint,group)]
curve[,x_unclipped := center+fifelse(vertex<=100L,-radius,radius)]
curve[,x_plot := fifelse(group=="gain",pmin(center,x_unclipped),pmax(center,x_unclipped))]
curve[,fill := colours[group]]
write_precise(curve,file.path(out,"half_violin_curves.tsv"))

# 33c4.3  Read the medians against the same control PC1 scale
# A positive PC1 is the more active side. The prominent adult difference
# changes sign when the plotted directions are corrected.
curve[,edition := factor(version,names(labels),labels)]
stats[,edition := factor(version,names(labels),labels)]
difference <- stats[,.(up_minus_down=median_pc1[group=="gain"]-median_pc1[group=="loss"]),
                    by=.(version,timepoint)]
print(difference)
p <- ggplot() +
    geom_hline(yintercept=0,colour="#555555",linetype="dotted") +
    geom_polygon(data=curve,aes(x_plot,pc1,group=interaction(timepoint,group),fill=group),alpha=.55) +
    geom_segment(data=stats,aes(x=center,xend=end,y=median_pc1,yend=median_pc1),linewidth=.55) +
    geom_text(data=stats,aes(x=center+.23*side,y=2.12,label=text,colour=group),size=3.3,
              show.legend=FALSE) +
    facet_wrap(vars(edition),nrow=1) +
    scale_x_continuous(breaks=c(0,1),labels=c("P12 / P13","Adult")) +
    scale_fill_manual(values=colours,labels=c("Up in mutant","Down in mutant")) +
    scale_colour_manual(values=colours) +
    coord_cartesian(ylim=c(-1.75,2.35),expand=FALSE,xlim=c(-.5,1.5)) +
    labs(title="H3K27me3 gains occupy more active compartments after the labels are corrected",
         subtitle="Each half shows the distribution of control PC1 among 25 kb bins. Black lines mark the medians.",
         x=NULL,y="Control PC1 score  (+ = A, − = B)",fill=NULL,
         caption="P12 histone signal is paired with the P13 contact map. The two panels use the same bins.") +
    theme_classic(base_size=11) +
    theme(legend.position="bottom",strip.background=element_blank(),strip.text=element_text(face="bold"))
ggsave(figure,p,width=10,height=5.1,device=grDevices::cairo_pdf)
cat("Saved",figure,"and all clipped vertices and medians in",out,"\n")
