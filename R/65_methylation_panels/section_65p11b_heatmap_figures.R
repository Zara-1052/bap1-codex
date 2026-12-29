# 65_methylation_panels/section_65p11b_heatmap_figures.R
# Which chromatin profiles account for the GST losses in this sample?
# Unit    One sampled significant peak, or one cluster of sampled peaks.
# Inputs  65p11 matrices, trees, means, standard errors and composition.
# Outputs 65_methylation_panels/figures/ gst_{control,change,profiles,composition}.pdf.
# From research/R in cleave run
# Rscript 65_methylation_panels/section_65p11b_heatmap_figures.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(pheatmap)})
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/heatmap_colors.R")
dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)
heatmap <- read_panel_file("heatmap.rds")
profiles <- read_panel_file("heatmap_profiles.tsv")
states <- read_panel_file("heatmap_state_composition.tsv")
directions <- read_panel_file("heatmap_direction.tsv")
mark_colors <- setNames(c("#333333","#984EA3","#FF7F00","#A65628","#4DAF4A","#377EB8",
                         "#E41A1C","#F781BF","#D6604D","#FDB863"),colnames(heatmap$control$matrix))

# 1. Control and log2 change use the same sampled rows but different
# Ward trees. A row in the first heatmap need not occupy the same
# position in the second heatmap. Compare by peak ID in heatmap.rds.
annotation <- data.frame(MeCP2=heatmap$peaks$mecp2_class,
       State=factor(heatmap$peaks$chromatin_state,levels=state_order),
       row.names=rownames(heatmap$control$matrix))
draw_heatmap <- function(measurement,title) {
  panel <- heatmap[[measurement]]
  path <- file.path(plot_dir,paste0("gst_",measurement,".pdf"))
  pheatmap(panel$matrix,color=heatmap_colors(),cluster_rows=panel$tree,cluster_cols=FALSE,
     cutree_rows=4L,show_rownames=FALSE,annotation_row=annotation,border_color=NA,
     annotation_colors=list(MeCP2=direction_colors,State=state_colors),
     fontsize=10,fontsize_col=11,main=title,filename=path,width=14,height=12)
  cat("Saved",path,"\n")
}
draw_heatmap("control","Control signal across 5,000 significant GST peaks (Z score, clipped to ±3)")
draw_heatmap("change","Mutant / control log2 change across the same peaks (clipped to ±3)")

# 2. Profile bars are means of the clipped control Z scores. Their
# error bars are the standard error across peaks in that cluster.
profiles$mark <- factor(profiles$mark,levels=names(mark_colors))
profiles_plot <- ggplot(profiles,aes(mark,mean_z,fill=mark))+
   geom_col(alpha=.8,show.legend=FALSE)+
   geom_errorbar(aes(ymin=mean_z-se,ymax=mean_z+se),width=.3)+
   geom_hline(yintercept=0,linetype="dashed",color="grey50")+
   facet_wrap(~cluster,ncol=2)+scale_fill_manual(values=mark_colors)+
   labs(title="Control signal by cluster",subtitle="Mean and standard error across sampled peaks",
        x=NULL,y="Mean Z score")+theme_bw(11)+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(plot_dir,"gst_profiles.pdf"),profiles_plot,width=12,height=9)

# 3. The share of a state and the share of losses are calculated
# separately within each cluster. Neither includes below-threshold peaks.
composition <- function(d,colors,title,legend) {
  order <- if (legend=="Peak call") sort(names(colors)) else names(colors)
  d$label <- factor(d$label,levels=order)
  ggplot(d,aes(cluster,frac,fill=label))+geom_col()+
    scale_y_continuous(labels=scales::label_percent())+scale_fill_manual(values=colors)+
    labs(title=title,x=NULL,y="Share of cluster",fill=legend)+theme_bw(11)
}
state_plot <- composition(states,state_colors,"Chromatin state","State")
direction_plot <- composition(directions,direction_colors,"MeCP2-GST direction","Peak call")
both <- state_plot+direction_plot+plot_annotation(title="Composition of the four control-signal clusters")
ggsave(file.path(plot_dir,"gst_composition.pdf"),both,width=14,height=6)
cat("Saved cluster profiles and composition in",plot_dir,"\n")
