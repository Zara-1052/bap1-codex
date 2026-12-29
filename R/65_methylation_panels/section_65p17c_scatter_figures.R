# 65_methylation_panels/section_65p17c_scatter_figures.R
# How does keeping one or two dots per gene affect the visible association?
# Unit    A measurement from one gene in one of four mark categories.
# Inputs  65p17 dot sets and 65p17b panel statistics, quadrant counts and limits.
# Outputs 65_methylation_panels/figures/gst_scatter.pdf with three four-panel pages.
# From research/R in cleave run
# Rscript 65_methylation_panels/section_65p17c_scatter_figures.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ggrepel)})
source("65_methylation_panels/panel_inputs.R")
panels <- read_panel_file("scatter_dots.rds")
names(panels) <- 68:70
geometry <- read_panel_file("scatter_geometry.tsv")
summary <- lapply(68:70,function(id) read_panel_file(paste0("lab",id,".tsv")))
names(summary) <- 68:70
example_genes <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")
ink <- c(Hypermethylated="#D7191C",Hypomethylated="#2C7BB6","5mC"="#E41A1C","5hmC"="#377EB8",
         "5mC only"="#E41A1C","5hmC only"="#377EB8","Both 5mC + 5hmC"="#984EA3")
dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)

# 1. Draw the active panel first. Keep the 99.5th percentile limits and
# 4% inset used by the lab. Quadrants omit both axes. Spearman
# correlations include all finite points even when outside the view.
scatter <- function(id) {
  page <- substr(id,1,2)
  counts <- geometry[geometry$panel==id,]
  bounds <- counts[1,]
  stats <- summary[[page]]
  stats <- stats[stats$panel==id,]
  d <- panels[[page]]
  d <- d[d$category==bounds$category,]
  labels <- if (page=="70") d[FALSE,] else d[d$gene %in% example_genes & d$modality!="5hmC",]
  caption <- switch(page,
    "68"=sprintf("%s genes, rho %.3f",format(stats$n_genes,big.mark=","),stats$spearman_rho),
    "69"=sprintf("%s genes, rho for 5mC %.3f and 5hmC %.3f",
        format(stats$n_genes,big.mark=","),stats$spearman_rho_5mC,stats$spearman_rho_5hmC),
    "70"=sprintf("%s genes, %s dots, pooled rho %.3f",format(stats$n_genes,big.mark=","),
             format(stats$n_dots,big.mark=","),stats$spearman_rho))
  counts$label <- sprintf("n=%d\n(%.0f%%)",counts$n,counts$pct)
  p <- ggplot(d,aes(x,y,color=color))+
     geom_hline(yintercept=0,linetype="dashed",linewidth=.3,color="grey50")+
     geom_vline(xintercept=0,linetype="dashed",linewidth=.3,color="grey50")+
     geom_point(alpha=switch(page,"68"=.3,"69"=.2,"70"=.25),size=switch(page,"68"=.8,"69"=.5,"70"=.6))+
     geom_text(data=counts,aes(x=label_x,y=label_y,label=label,hjust=hjust,vjust=vjust),
               color="grey25",size=2.8,inherit.aes=FALSE)+
     scale_color_manual(values=ink)+guides(color=guide_legend(override.aes=list(alpha=1,size=2)))+
     coord_cartesian(xlim=c(-1,1)*bounds$x_limit,ylim=c(-1,1)*bounds$y_limit)+
     labs(title=paste(id,bounds$category),subtitle=caption,
         x="Mutant minus control (fraction)",y="Mean assigned GST fold (log2)",color=NULL)+
     theme_bw(11)+theme(legend.position="bottom",panel.grid.minor=element_blank())
  if (nrow(labels)) p <- p+geom_text_repel(data=labels,aes(label=gene),color="black",
                 seed=42,size=2.5,fontface="italic",max.overlaps=15)
  p
}
active <- scatter("69a")
print(summary[["69"]][1,])

# 2. A separate page for each question keeps the measured population
# visible. The pooled coefficient on the last page is historical only.
titles <- c("68"="Combined 5mC and 5hmC fraction versus mean GST fold",
    "69"="Separate 5mC and 5hmC changes in the same genes",
    "70"="Only significant changes, with two dots for genes called for both marks")
path <- file.path(plot_dir,"gst_scatter.pdf")
pdf(path,width=14,height=11,useDingbats=FALSE)
for (page in names(titles)) {
  parts <- lapply(paste0(page,letters[1:4]),function(id) if (id=="69a") active else scatter(id))
  plot <- wrap_plots(parts,ncol=2,guides="collect")+plot_annotation(title=titles[[page]])
  print(plot & theme(legend.position="bottom"))
}
dev.off()
cat("Saved the complete three-page scatter collection to",path,"\n")
