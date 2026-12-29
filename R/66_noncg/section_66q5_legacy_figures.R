# 66_noncg/section_66q5_legacy_figures.R
# How much of the GST fold is associated with the merged CG signal?
# Unit  one assayed GST region or one rate within a named peak class
# Inputs  66q3 regression data, classes and tests, plus 66q4 chromatin labels
# Outputs  66_noncg/figures/{56a_b_d_gst,56c_f_chromatin}.pdf and the plotted tables
# Working directory  research/R. Rscript 66_noncg/section_66q5_legacy_figures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy56"
figures <- "66_noncg/figures"
d <- readRDS(file.path(out,"measured.rds"))
classes <- fread(file.path(out, "classes.tsv"))
ranks <- fread(file.path(out, "rank_tests.tsv"))
state <- fread(file.path(out, "chromatin_summary.tsv"))[coordinates == "original"]
colors <- c("MeCP2 Up" = "#C34E25","MeCP2 Down" = "#66519B","Not Significant" = "#718293")
style <- theme_minimal(base_size = 10.5) + theme(panel.grid.minor = element_blank(),
         panel.grid.major.x = element_blank(), legend.position = "bottom", legend.title = element_blank(),
         plot.title = element_text(face = "bold",size = 11))

# 66q5.1  Compare all measured peaks and the two CG gain classes ----------
# Preserve the original linear fit with intercept and a pointwise 95%
# band. The underlying 202,574 intervals are in 66q3's complete table.
measured <- d[is.finite(cg_mc_log2fc) & is.finite(Fold)]
fit <- lm(Fold ~ cg_mc_log2fc, data = measured)
grid <- data.frame(cg_mc_log2fc = seq(min(measured$cg_mc_log2fc),max(measured$cg_mc_log2fc),length.out = 80))
line <- cbind(grid, as.data.frame(predict(fit,grid,interval = "confidence")))
write_precise(line,file.path(out,"plot_regression.tsv"))
scatter <- ggplot(measured, aes(cg_mc_log2fc,Fold)) +
       geom_hline(yintercept = 0, colour = "grey50",linetype = 2) +
       geom_vline(xintercept = 0, colour = "grey50",linetype = 2) +
       geom_point(aes(colour = mecp2_class), size = .34, alpha = .065) +
       geom_ribbon(data = line, aes(ymin = lwr,ymax = upr,y = fit), fill = "#274863", alpha = .25) +
       geom_line(data = line,aes(y = fit),colour = "#274863",linewidth = .7) +
       scale_colour_manual(values = colors,guide = guide_legend(override.aes = list(alpha = 1,size = 2))) +
       labs(title = "Local CG and GST changes", subtitle = sprintf("%s intervals    R² = %.4f",
               format(nrow(measured),big.mark = ","),summary(fit)$r.squared),
            x = "Merged 5mCG signal log₂ ratio", y = "GST log₂ fold change") + style
up <- classes[category != "Total MeCP2-Up"]
up[, display := fifelse(category == "CG-Concordant","CG increases","CG unchanged\nor lower")]
bars <- ggplot(up,aes(display,n_peaks,fill = display)) + geom_col(width = .63) +
       geom_text(aes(label = sprintf("%d\n%.1f%%",n_peaks,pct)), vjust = -.15,size = 3.4) +
       scale_fill_manual(values = c("#C34E25","#66519B"), guide = "none") +
       scale_y_continuous(expand = expansion(mult = c(0,.2))) +
       labs(title = "GST gains by CG direction", subtitle = "Adjusted P below 0.05",x = NULL,y = "Intervals") + style
sig <- measured[mecp2_class != "Not Significant"]
density_plot <- ggplot(sig,aes(residual,fill = mecp2_class)) + geom_density(alpha = .62, colour = NA) +
       geom_vline(xintercept = 0,linetype = 2,colour = "grey40") + scale_fill_manual(values = colors) +
       labs(title = "Residuals at significant peaks",subtitle = "Observed minus predicted log₂ fold",
            x = "GST residual",y = "Density") + style
density_data <- as.data.table(ggplot_build(density_plot)$data[[1]])
write_precise(density_data[, .(group, fill, x, density)], file.path(out,"plot_density.tsv"))
first <- (scatter | bars | density_plot) +
    plot_annotation(title = "The local CG ratio explains little of the variation in GST",
                    caption = "The CG signal is averaged across the entire peak. No increase does not establish the contribution of a different sequence context.",
                    tag_levels = "A")
ggsave(file.path(figures,"56a_b_d_gst.pdf"),first,width = 14,height = 5.2,device = cairo_pdf)

# 66q5.2  Show individual levels and the original ordered state assignment
levels <- melt(sig, id.vars = c("Chr","Start","End","mecp2_class"),
          measure.vars = c("cg_mc_ctrl","cg_mc_mut"),variable.name = "condition",value.name = "signal")
levels[, condition := factor(condition,levels = c("cg_mc_ctrl","cg_mc_mut"),labels = c("Control","Mutant"))]
write_precise(levels, file.path(out,"plot_levels.tsv.gz"))
test <- ranks[comparison %in% c("CG_control","CG_mutant")]
test[, condition := fifelse(comparison == "CG_control","Control","Mutant")]
test[, label := paste("P",format.pval(p_value,digits = 2,eps = 2.2e-16))]
violin <- ggplot(levels,aes(mecp2_class,signal,fill = mecp2_class)) +
        geom_violin(scale = "width",alpha = .6) + geom_boxplot(width = .12,outlier.size = .15) +
        geom_text(data = test,aes(x = 1.5,y = Inf,label = label),inherit.aes = FALSE,vjust = 1.3,size = 3) +
        facet_wrap(~condition) + scale_fill_manual(values = colors,guide = "none") +
        labs(title = "5mCG signal at significant GST peaks",subtitle = "Nominal rank-sum tests",
             x = NULL,y = "Mean BigWig signal per base") + style
state[, class := gsub("_", " ", chromatin_state)]
marks <- ggplot(state,aes(peak_class,pct,fill = class)) + geom_col(width = .65) +
         scale_fill_brewer(palette = "Set2",guide = guide_legend(nrow = 3)) +
         labs(title = "Chromatin annotations of GST gains",subtitle = "The historical state rule prioritizes promoters",
              x = NULL,y = "Share of intervals (%)") + style
second <- (violin | marks) + plot_annotation(tag_levels = "A",
          caption = "The non-CG candidate label denotes a GST gain without a positive local CG ratio. It is a screening category.")
ggsave(file.path(figures,"56c_f_chromatin.pdf"),second,width = 12,height = 5.6,device = cairo_pdf)
cat("Saved the two signal figures in",figures,"and their data in",out,"\n")
