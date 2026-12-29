# 65_histones/01_runs/section_65g3_explain_choices.R
# Why do peak geometry and selection affect the size and appearance of a histone response?
# Unit    One model in the crossed comparison or one library in each PCA.
# Inputs  65b4 call counts and 65g score tables.
# Outputs 65_histones/01_runs/figures/{counts,pca}.pdf and matching plotted tables.
# From research/R in cleave run   Rscript 65_histones/01_runs/section_65g3_explain_choices.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
root <- "65_histones/01_runs"
out <- file.path(root,"figures")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
counts <- read.delim(file.path(root,"early_ub/factorial/calls.tsv"))
scores <- read.delim(file.path(root,"partitions/pca_scores.tsv"))
common <- theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),
     plot.title=element_text(face="bold",size=12),axis.text=element_text(colour="#34444A"),
     legend.position="bottom",strip.text=element_text(face="bold"))
headings <- theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=11),
         plot.caption=element_text(hjust=0,size=9),plot.margin=margin(12,14,10,12))

# 1. Match the parent full peaks before comparing count rules.
# The tested set is identical in all four cells. The y axis is
# the number of discoveries, not a fold change.
matched <- subset(counts,population=="common")
matched$unit <- ifelse(endsWith(matched$name,"reads"),"Extended mates","Assigned pairs")
matched$width <- ifelse(startsWith(matched$name,"full"),"Full peak","401 bp summit")
matched$width <- factor(matched$width,c("Full peak","401 bp summit"))
matched$unit <- factor(matched$unit,c("Extended mates","Assigned pairs"))
matched$label <- format(matched$calls,big.mark=",",trim=TRUE)
stopifnot(length(unique(matched$n))==1L)
write_precise(matched,file.path(out,"counts.tsv"))
dodge <- position_dodge(width=.72)
contrast <- ggplot(matched,aes(width,calls,fill=unit))+
  geom_col(position=dodge,width=.63)+geom_text(aes(label=label),position=dodge,vjust=-.5,size=3.8)+
  scale_fill_manual(values=c("Extended mates"="#116B65","Assigned pairs"="#806198"))+
  scale_y_continuous(limits=c(0,3200),expand=expansion(mult=c(0,.02)),labels=function(z) format(z,big.mark=","))+
  labs(title="P12 H2AK119ub discoveries depend on both choices",
     subtitle=sprintf("Same %s parent peaks and eight libraries in every test",format(matched$n[1],big.mark=",")),
     x=NULL,y="Significant intervals (FDR < 0.05)",fill=NULL,
     caption="Added diagnostic using the surviving alignments. Each group contains four animals.\nThe 125 bp extension pass counts mates. The paired pass assigns uniquely overlapping templates.")+
  common+headings+theme(panel.grid.major.x=element_blank())
ggsave(file.path(out,"counts.pdf"),contrast,width=8.7,height=5.2,device=cairo_pdf,bg="white")

# 2. The selected rows in the right column depend on the same
# genotype that colors the points. Use shape to identify collection
# year, and print variance percentages on the axes of each panel.
d <- subset(scores,method=="audit")
d$group <- factor(d$genotype,c("ctrl","mut"),c("Control","Mutant"))
d$year <- factor(d$collection)
write_precise(d,file.path(out,"pca.tsv"))
panel <- function(z,mark,population) {
  x <- z[z$mark==mark & z$set==population,]
  stopifnot(nrow(x)==8L,length(unique(x$PC1_pct))==1L)
  title <- if (population=="all") "All measured" else "FDR < 0.05"
  label <- sprintf("%s   /   %s   /   %s peaks",mark,title,format(x$regions[1],big.mark=","))
  ggplot(x,aes(PC1,PC2,colour=group,shape=year))+
    geom_hline(yintercept=0,linewidth=.3,colour="grey75")+
    geom_vline(xintercept=0,linewidth=.3,colour="grey75")+
    geom_point(size=3,alpha=.94)+
    scale_colour_manual(values=c(Control="#326D9A",Mutant="#B14F33"))+
    scale_shape_manual(values=c("2023"=16,"2024"=17))+
    labs(title=label,x=sprintf("PC1 (%.1f%%)",x$PC1_pct[1]),
         y=sprintf("PC2 (%.1f%%)",x$PC2_pct[1]),colour=NULL,shape="Collection")+
    common+theme(plot.title=element_text(size=10.5))
}
first <- panel(d,"H2AK119ub","all")
second <- panel(d,"H2AK119ub","called")
figure <- ((first+second)/(panel(d,"H3K27ac","all")+panel(d,"H3K27ac","called"))/
        (panel(d,"H3K27me3","all")+panel(d,"H3K27me3","called")))+
  plot_layout(guides="collect")+
  plot_annotation(title="Selection changes the apparent separation of P12 samples",
     subtitle="The same eight libraries appear on each side of a row. Each panel has its own principal axes.",
     caption="Laboratory normalized counts transformed as log2(count + 1). Regions centered without rescaling.\nSeparation on significance-selected sites is not an independent test of the genotype difference.",
     theme=headings)
figure <- figure & theme(legend.position="bottom")
ggsave(file.path(out,"pca.pdf"),figure,width=10.5,height=10.6,bg="white",device=cairo_pdf)
cat("Saved the four-way comparison and six PCA panels in",out,"\n")
