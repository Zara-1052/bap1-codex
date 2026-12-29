# 97_conference/section_97cf10_syt1_figure.R
# Does the adult gene summary describe every position within Syt1?
# Unit: one 780 bp bin from 97cf07. Plot reads of DNA and chromatin
# on separate scales. The RNA means are available in the source table.
# Inputs: 97cf07 browser means, count denominators and reduced exons.
# Outputs: figures/Syt1.pdf, browser_plot.tsv.gz and gene_labels.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf10_syt1_figure.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(patchwork)
})
source("shared/precision.R")
out <- "97_conference/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tables <- "97_conference/tables"
signals <- read.delim(file.path(tables,"browser_tracks.tsv.gz"))
exons <- read.delim(file.path(tables,"browser_exons.tsv"))
limits <- c(108280000,109060000)
shown <- c("H2AK119ub","5mC","5hmC")
names_mark <- c(H2AK119ub="H2AK119ub",`5mC`="5mCG",`5hmC`="5hmCG")

# 1. Use percentage units for the two chemical forms and differences.
# Expose empty bins. In the historic display they were assigned zero.
profile <- signals %>% filter(mark %in% shown) %>%
    mutate(control=multiplier*average_ctrl,mutant=multiplier*average_mut,
           gap=available_ctrl==0 | available_mut==0)
genes <- exons %>% group_by(name,strand) %>%
    summarise(left=min(start),right=max(end),.groups="drop")
print(genes)
print(count(profile,mark,gap))
write_precise(profile,file.path(out,"browser_plot.tsv.gz"))
write_precise(genes,file.path(out,"gene_labels.tsv"))

# 2. Share the x axis, but keep abundance and differences on independent
# scales. Both averages include all four submitted DNA pools. The splice
# model below is the union of knownGene exons for each named gene.
track <- function(mark_name) {
    d <- filter(profile,mark==mark_name)
    amount <- d %>% select(center,control,mutant) %>%
        tidyr::pivot_longer(c(control,mutant),names_to="series",values_to="value")
    multiple <- unique(d$multiplier)
    unit <- if (multiple==100) "%" else "signal"
    top <- if (multiple==100) 100 else max(20,ceiling(max(amount$value)))
    levels <- ggplot(amount,aes(center,value,colour=series)) +
        geom_line(linewidth=.37) +
        scale_colour_manual(values=c(control="#136A70",mutant="#B5442E"),name=NULL) +
        scale_y_continuous(limits=c(0,top),expand=c(0,0)) +
        coord_cartesian(xlim=limits,expand=FALSE) +
        labs(x=NULL,y=paste0(names_mark[[mark_name]],"\n",unit)) + theme_minimal(base_size=10.5) +
        theme(axis.text.x=element_blank(),panel.grid.minor=element_blank())
    levels
}
diff_curves <- profile %>% filter(mark!="H2AK119ub") %>%
    mutate(assay=if_else(mark=="5mC","5mCG","5hmCG"))
change <- ggplot(diff_curves,aes(center,change)) +
    geom_vline(data=filter(diff_curves,gap),aes(xintercept=center),colour="grey85") +
    geom_hline(yintercept=0,colour="grey50") + geom_line(colour="#334B6A",linewidth=.45) +
    coord_cartesian(xlim=limits,expand=FALSE) + facet_wrap(~assay,nrow=2) + theme_minimal(base_size=10.5) +
    theme(axis.text.x=element_blank(),panel.grid.minor=element_blank()) + labs(x=NULL,y="Mutant minus control\n(points)")
gene_track <- ggplot(genes) +
    geom_segment(aes(x=left,xend=right,y=.4,yend=.4)) +
    geom_rect(data=exons,aes(xmin=start,xmax=end,ymin=.28,ymax=.52),fill="#1D3547") +
    geom_text(aes(x=(left+right)/2,y=.72,label=name),fontface="italic",size=3.5) +
    coord_cartesian(xlim=limits,ylim=c(0,1),expand=FALSE) +
    scale_x_continuous(labels=function(v) sprintf("%.1f",v/1e6)) + theme_minimal(base_size=10.5) +
    theme(axis.text.y=element_blank(),panel.grid.minor=element_blank(),panel.grid.major.y=element_blank()) +
    labs(x="Chromosome 10 (Mb, mm10)",y=NULL)
figure <- wrap_plots(c(lapply(shown,track),list(change,gene_track)),ncol=1,
                   heights=c(1,1,1,2.25,.65),guides="collect") +
    plot_annotation(title="Adult chromatin and DNA across Pawr and Syt1",
         caption="Grey lines identify bins with empty DNA tracks. A displayed zero there gives no evidence of absent modification.") &
    theme(legend.position="top")
ggsave(file.path(out,"Syt1.pdf"),figure,width=10.8,height=8,device=cairo_pdf)
cat("Saved the locus and labeled track means in",out,"\n")
