# 34_regional/section_34y1_cg_figure.R
# Can the same H2AK119ub change accompany opposite 5hmCG changes?
# Unit  one crossed quintile group or one contrast of weighted groups
# Inputs  34g unadjusted grid and 34o2 matched effects
# Outputs  34_regional/figures/cg_axes.pdf and tables/cg_plot_{cells,contrasts}.tsv
# Working directory  research/R. Rscript 34_regional/section_34y1_cg_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "34_regional/tables"
figures <- "34_regional/figures"
dir.create(figures,showWarnings = FALSE)
grid <- release_precision(fread(file.path(out,"axis25_grid.tsv")))
matched <- release_precision(fread(file.path(out,"balance_effects.tsv")))

# 34y1.1  Give every DNA component the same scale ------------------------
# A positive change runs toward red. Within any one row, moving right
# means a more positive PC1 shift. Retain the count behind each mean.
cells <- melt(grid,id.vars = c("U_quintile","PC_quintile","bins","n_CG"),
        measure.vars = names(cg_labels),variable.name = "outcome",value.name = "change",variable.factor = FALSE)
cells[, label := effect_label(change)]
cells[, text := ifelse(abs(change) >= 1.66,"white",ink)]
cells[, count := formatC(bins,format = "d",big.mark = ",")]
print(cells[U_quintile == 5L & PC_quintile %in% c(1L,5L), .(PC_quintile,outcome,bins,change)])
write_precise(cells,file.path(out,"cg_plot_cells.tsv"))
heatmap <- function(endpoint,tag) {
    frame <- cells[outcome == endpoint]
    ggplot(frame,aes(PC_quintile,U_quintile)) +
        geom_tile(aes(fill = change),colour = "white",linewidth = .5) +
        geom_text(aes(y = U_quintile + .09,label = label,colour = text),fontface = "bold",size = 3.7) +
        geom_text(aes(y = U_quintile - .21,label = count,colour = text),size = 2.7) +
        scale_colour_identity() +
        scale_fill_gradientn(colours = ramp,limits = c(-2.8,2.8),breaks = -2:2,oob = scales::squish,
             guide = guide_colourbar(title = "Change in percentage points",title.position = "left",
                                     barwidth = 9,barheight = .6)) +
        scale_x_continuous(breaks = 1:5,expand = c(0,0)) + scale_y_continuous(breaks = 1:5,expand = c(0,0)) +
        labs(title = paste(tag,cg_labels[[endpoint]],sep = "   "),x = "PC1 change quintile   (toward B → toward A)",
             y = if (tag == "A") "H2AK119ub change quintile" else NULL) +
        axis_theme + theme(plot.title.position = "panel",legend.title = element_text(size = 9))
}
a <- heatmap("total","A")
b <- heatmap("hmc","B")
c_plot <- heatmap("mc","C")

# 34y1.2  Repeat the extreme comparisons after balancing other differences
# Numeric labels and points give the estimate. The interval holds
# the 34o1 weights fixed and resamples entire chromosomes.
contrasts <- matched[mode == "baseline" & outcome %in% names(cg_labels),
        .(test,outcome,contrast,chrom_low,chrom_high)]
contrasts[, predictor := substr(test,1L,1L)]
contrasts[, band := as.integer(sub(".*([15])$","\\1",test))]
contrasts[, y := ifelse(band == 1L,2.4,.4) + c(.38,0,-.38)[match(outcome,names(cg_labels))]]
contrasts[, label := effect_label(contrast)]
write_precise(contrasts,file.path(out,"cg_plot_contrasts.tsv"))
interval_panel <- function(subject,title,axis) {
    ggplot(contrasts[predictor == subject],aes(contrast,y,colour = outcome)) +
        geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
        geom_hline(yintercept = 1.4,colour = "#d6e0e5",linewidth = .3) +
        geom_segment(aes(x = chrom_low,xend = chrom_high,yend = y),linewidth = .65) +
        geom_point(size = 2.7) +
        geom_text(aes(label = label),x = 2.64,hjust = 1,size = 3.1,show.legend = FALSE) +
        scale_colour_manual(values = cg_colours,limits = names(cg_labels),labels = cg_labels) +
        scale_y_continuous(limits = c(-.27,3.1),breaks = c(2.4,.4),
            labels = paste(axis,c("lowest fifth","highest fifth")),expand = c(0,0)) +
        scale_x_continuous(limits = c(-1.56,2.67),breaks = seq(-1.5,1.5,.5),expand = c(0,0)) +
        labs(title = title,x = "Difference in mean change (percentage points)",y = NULL) + axis_theme
}
d <- interval_panel("U","D   Higher vs lower H2AK119ub change","ΔPC1")
e <- interval_panel("P","E   Higher vs lower PC1 change","ΔH2AK119ub")
top <- (a | b | c_plot) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
bottom <- (d | e) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
page <- (top / bottom) + plot_layout(heights = c(1.23,1)) +
    plot_annotation(title = "H2AK119ub and compartment shifts track different parts of the CG response",
        subtitle = sprintf("Adult cerebellum   ·   Mutant minus control   ·   %s bins of 25 kb   ·   %s common CpGs",
             formatC(sum(grid$bins),format = "d",big.mark = ","),formatC(sum(grid$n_CG),format = "d",big.mark = ",")),
        caption = paste("A–C show mean change and the number of bins in each cell. Ranks increase from 1 to 5.",
                        "D–E balance sequence, starting chromatin and the other change across six splits. Lines show 95% chromosome bootstrap ranges.",
                        sep = "\n"),theme = page_theme)
ggsave(file.path(figures,"cg_axes.pdf"),page,width = 13.5,height = 9.2,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"cg_axes.pdf"),"and both plotting tables\n")
