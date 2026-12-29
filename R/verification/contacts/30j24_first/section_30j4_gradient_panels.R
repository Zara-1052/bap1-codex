# 30_loops/section_30j4_gradient_panels.R
# Does the correlation reflect mutant change or the starting signal at an anchor?
# Unit  one loop arm and the median loop effect in each of ten acetylation groups
# Inputs  30j3 point table, fitted lines, tails, correlations and decile summaries
# Outputs  30_loops/figures/ac_gradients.pdf
# Working directory  research/R. Rscript 30_loops/section_30j4_gradient_panels.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
setDTthreads(1L)
out <- "30_loops/tables"
figure <- "30_loops/figures/ac_gradients.pdf"
points <- fread(file.path(out,"ac_grade_points.tsv.gz"))
deciles <- fread(file.path(out,"ac_deciles.tsv"))
fits <- fread(file.path(out,"ac_gradient_fits.tsv"))
edition_names <- c(mariner="Earlier 5 × 5",earlier="First 3 × 3",earlier_wide="With full peaks",
                   later_lab="Later lab file",finest="Finest with BED correction")
axes <- c(delta_fold="H3K27ac change (log₂ mutant / control)",bigwig="Control track, default mean (log₁₀)",
          diffbind="Control concentration (log₂)",native="Control track, native mean (log₁₀)")

# 30j4.1  Plot the original decile trend and the line fitted on all arms
# The two describe different aspects of the data. A roughly linear trend
# in the central deciles can coexist with steeper changes in a tail.
gradient_plot <- function(version,name,title) {
    shown <- points[edition==version & x_axis==name & visible==TRUE]
    grades <- deciles[edition==version & x_axis==name]
    fit <- fits[edition==version & x_axis==name]
    stopifnot(nrow(fit)==1L,fit$shown==nrow(shown),sum(grades$n)==fit$n)
    subtitle <- sprintf("%s arms, Spearman ρ = %+.3f",format(fit$n,big.mark=","),fit$rho)
    graph <- ggplot() +
        geom_hline(yintercept=0,linetype="dotted",colour="#666666") +
        geom_point(data=shown,aes(x,y),colour="#384f66",alpha=.11,size=.42,shape=16) +
        geom_ribbon(data=grades,aes(xm,ymin=lo,ymax=hi),fill="#df7636",alpha=.25) +
        geom_line(data=grades,aes(xm,ym),colour="#ab4200",linewidth=.73) +
        geom_point(data=grades,aes(xm,ym),colour="#ab4200",size=1.7) +
        geom_segment(data=fit,aes(x=xmin,xend=xmax,y=intercept+slope*xmin,yend=intercept+slope*xmax),
                     colour="#036a7d",linewidth=.64,linetype="dashed") +
        coord_cartesian(ylim=c(fit$ymin,fit$ymax),expand=FALSE) +
        labs(title=title,subtitle=subtitle,x=axes[[name]],y="Loop change (log₂ mutant / control)") +
        theme_classic(base_size=10) +
        theme(plot.title=element_text(face="bold",size=11),plot.subtitle=element_text(size=10))
    if (name=="delta_fold") graph <- graph+geom_vline(xintercept=0,linewidth=.4,linetype="dotted")
    graph
}
main <- gradient_plot("later_lab","delta_fold","A   Change in H3K27ac")
print(fits[edition=="later_lab",.(x_axis,n,shown,rho)])
control <- gradient_plot("later_lab","diffbind","B   Starting level in the selected peak")
summary_track <- gradient_plot("later_lab","bigwig","C   Starting level across the anchor")
raw_track <- gradient_plot("later_lab","native","D   Same anchor from the original runs")
first <- (main + control) / (summary_track + raw_track) +
    plot_annotation(title="Acetylation change and starting level give different gradients",
        subtitle="Adult lab selection. Each end with a control H3K27ac overlap contributes once per loop.",
        caption=paste("Orange shows the median and middle half in each decile. Dashed lines show least-squares fits.",
                      "The outer 0.5% of loop changes at each tail are hidden only for the points.",sep="\n"))

# 30j4.2  Show the effect of the successive coordinate and contact choices
# The first panel is a reconstruction from the surviving per-resolution
# tests. Its old normalized counts do not support a new significance test.
previous <- gradient_plot("mariner","delta_fold","E   Original coverage-normalized 5 × 5")
early <- gradient_plot("earlier","delta_fold","F   Raw 3 × 3 with earlier anchors")
wide <- gradient_plot("earlier_wide","delta_fold","G   Same loops with full peak widths")
finest <- gradient_plot("finest","delta_fold","H   Finest positions with BED conversion")
second <- (previous + early) / (wide + finest) +
    plot_annotation(title="The positive association persists across loop selections",
        subtitle="Historical comparisons. Panels E and F use the annotated summit windows for overlap.",
        caption=paste("Repeated ends enter more than once. See section 30j for the single-coordinate analysis.",
                      "The earliest plotted table was removed. Its archived n and rounded correlation are recoverable.",sep="\n"))
grDevices::cairo_pdf(figure,width=10.8,height=8.7,onefile=TRUE)
print(first)
print(second)
invisible(dev.off())
cat("Saved both pages in",figure,"\n")
