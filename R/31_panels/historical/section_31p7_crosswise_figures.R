# 31_panels/historical/section_31p7_crosswise_figures.R
# Do rows with opposite apparent enrichment reverse the association map?
# Unit  a displayed matrix cell, a June cluster or its two-dimensional location
# Inputs  31p4 normalized matrices and correlation, 31p5 aligned changes
# Outputs  31_panels/historical/crosswise/{display.tsv.gz,cluster_rows.tsv,
#          embedding.tsv,cluster_status.tsv} and historical figures
# Working directory  research/R. Rscript 31_panels/historical/section_31p7_crosswise_figures.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(ggrepel);library(patchwork)})
source("shared/precision.R")
source("34_regional/figure_values.R")
out <- "31_panels/historical/crosswise"
original <- readRDS(file.path(out,"matrices.rds"))
effects <- fread(file.path(out,"statistics.tsv"))
figures <- file.path(out,"figures")
dir.create(figures,showWarnings=FALSE)

# 31p7.1  Read the displayed values before interpreting a color change ----
# Association panels clip the normalized z-score at the 95th percentile
# of the absolute values. The correlation display uses the columns of
# that same matrix. The alternate log ratios do not feed these colors.
cells <- statuses <- clusters <- list()
for (name in names(original)) {
    x <- original[[name]]
    m <- x$values[x$axis1,x$axis2,drop=FALSE]
    for (metric in c("association","correlation")) {
        values <- if (metric=="association") m else x$corX
        limit <- if (metric=="association") quantile(abs(m),.95,names=FALSE) else 1
        cells[[length(cells)+1L]] <- data.table(archive=name,metric,
            row=as.vector(row(values)),column=as.vector(col(values)),
            X=rownames(values)[as.vector(row(values))],Y=colnames(values)[as.vector(col(values))],
            value=as.vector(values),limit)
    }

    # 31p7.2  Recover the five row clusters when both dimensions fit ------
    # The package attempts the same cut for every matrix. Its UMAP
    # requires at least 15 neighbors. Only June retained a UMAP PDF.
    eligible <- x$clustered && nrow(m)>5L
    statuses[[name]] <- data.table(archive=name,rows=nrow(m),columns=ncol(m),fit=x$clustered,
          five_groups=eligible,neighbors_available=nrow(m)>15L,has_embedding=name=="June")
    if (!eligible) next
    assignments <- cutree(x$rows$fit,k=5L)[rownames(x$values)]
    silhouette <- cluster::silhouette(assignments,dist(x$values))
    averages <- summary(silhouette)$clus.avg.widths
    clusters[[name]] <- data.table(name=names(assignments),group=assignments,
             silhouette=as.numeric(silhouette[,"sil_width"]),mean_group=as.numeric(averages[assignments]))
}
display <- rbindlist(cells)
levels <- rbindlist(clusters,idcol="archive")
print(rbindlist(statuses))
write_precise(display,file.path(out,"display.tsv.gz"))
write_precise(levels,file.path(out,"cluster_rows.tsv"))
write_precise(rbindlist(statuses),file.path(out,"cluster_status.tsv"))

# 31p7.3  Recompute the projection from the restored June input ----------
# No worker state was archived for the original projection. Set a new
# seed for an inspectable layout. Relative positions are exploratory.
set.seed(42L)
coordinates <- umap::umap(original$June$values)$layout
embedding <- levels[archive=="June"]
stopifnot(identical(embedding$name,rownames(original$June$values)))
embedding[, `:=`(x=coordinates[,1L],y=coordinates[,2L])]
write_precise(embedding,file.path(out,"embedding.tsv"))
p <- ggplot(embedding,aes(x,y,color=factor(group),label=sub("@adult_DPA","",name))) +
    geom_point() + ggrepel::geom_text_repel(seed=42,size=3,max.overlaps=100) +
    axis_theme + labs(x="UMAP 1",y="UMAP 2",title="June overlap profiles",
             subtitle="New projection of the normalized association matrix. Color shows the original clustering rule.")
ggsave(file.path(figures,"june_projection.pdf"),p,width=8.8,height=6.4,device=grDevices::cairo_pdf)

# 31p7.4  Compare the rendered quantity with the signed ratio -------------
z <- effects[archive=="June"]
p <- ggplot(z,aes(log2OE_perm,log2_ratio,color=switched)) +
    geom_hline(yintercept=0,linewidth=.3,color=text_alt) +
    geom_vline(xintercept=0,linewidth=.3,color=text_alt) +
    geom_abline(slope=1,intercept=0,linetype=2,color="grey65") +
    geom_point(alpha=.73,size=1.6) + scale_color_manual(values=c(blue,rust),labels=c("Same sign","Opposite sign")) +
    axis_theme + labs(x="Exported log₂ observed / expected",y="Ratio using the permuted column")
whole <- p + coord_equal() + ggtitle("All 625 directed pairs")
zoom <- p + coord_equal(xlim=c(-.45,.45),ylim=c(-.45,.45)) + ggtitle("Near zero")
comparison <- whole + zoom + plot_layout(guides="collect") +
    plot_annotation(title="A reversed lookup changes 24 June signs",
         subtitle="Both axes use the same observed count. Only the permuted side changes.") &
    theme(legend.position="bottom")
ggsave(file.path(figures,"june_orientation.pdf"),comparison,width=10.6,height=5.95,device=grDevices::cairo_pdf)
for (name in names(original)) {
    pages <- list()
    for (label in c("association","correlation")) {
        d <- display[archive==name & metric==label]
        bound <- unique(d$limit)
        pages[[label]] <- ggplot(d,aes(row,column,fill=value)) +
             geom_tile() + coord_equal() +
             scale_x_continuous(breaks=seq_len(max(d$row)),labels=unique(d$X),expand=c(0,0)) +
             scale_y_continuous(breaks=seq_len(max(d$column)),labels=unique(d$Y),expand=c(0,0)) +
             scale_fill_gradientn(colors=ramp,limits=c(-bound,bound),oob=scales::squish) +
             axis_theme + theme(axis.text=element_text(size=6.7),axis.text.x=element_text(angle=90,hjust=1)) +
             labs(x=NULL,y=NULL,title=if (label=="association") "Normalized z-score" else "Correlation of columns")
    }
    pair <- pages$association + pages$correlation + plot_annotation(title=name)
    ggsave(file.path(figures,paste0(name,".pdf")),pair,width=13.8,height=7.2,device=grDevices::cairo_pdf)
}
cat("Saved all association cells and restored ordering in",figures,"\n")
