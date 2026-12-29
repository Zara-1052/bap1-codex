# 36_architecture/section_36n3_range_figure.R
# Does the regional relationship persist across the distribution of normal changes?
# Unit  one 1 Mb region or a mean per normal contact-range decile
# Inputs  36l6 scatterplot values, decile assignments and fitted library comparisons
# Outputs  36_architecture/figures/range.pdf and tables/range_plot_labels.tsv
# Working directory  research/R. Rscript 36_architecture/section_36n3_range_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "36_architecture/tables"
figures <- "36_architecture/figures"
dir.create(figures, showWarnings = FALSE)
points <- fread(file.path(out,"range_plot_values.tsv.gz"))
deciles <- fread(file.path(out,"range_deciles.tsv"))
spec <- data.table(assay = rep(c("range","hmc"),each = 2L), contrast = rep(c("controlAge","interaction"),2L),
     title = c("A   Control age change in range","B   Genotype × age for range",
               "C   Control age change in 5hmCG","D   Genotype × age for 5hmCG"),
     unit = rep(c("Change in log₂ ratio","Percentage points"),each = 2L))

# 36n3.1  Plot each locus once and align the means to their actual x values
# Bins are grouped by the external predictor alone. Use the mean x in
# each decile, without replacing the observed spacing by equally spaced ranks.
scatter <- summaries <- list()
for (i in seq_len(nrow(spec))) {
    field <- paste(spec$assay[i],spec$contrast[i],sep = "_")
    selected <- data.table(x = points$reference_log_range_change, y = points[[field]])
    selected <- selected[is.finite(x) & is.finite(y)]
    summaries[[i]] <- cbind(spec[i], n = nrow(selected), r = cor(selected$x,selected$y))
    scatter[[i]] <- selected
}
labels <- rbindlist(summaries)
labels[, label := sprintf("r = %+.3f     %s bins", r, format(n,big.mark = ",",trim = TRUE))]
print(labels)
write_precise(labels,file.path(out,"range_plot_labels.tsv"))

# 36n3.2  Use the same healthy developmental change in all four panels -----
range_panel <- function(i) {
    means <- deciles[assay == spec$assay[i] & contrast == spec$contrast[i]]
    width <- if (i <= 2L) green else purple
    ggplot(scatter[[i]],aes(x,y)) +
       geom_hline(yintercept = 0,colour = text_alt,linetype = "dotted") +
       geom_point(colour = "#567387",alpha = .30,size = .82,shape = 16) +
       geom_line(data = means, aes(y = estimate), colour = width, linewidth = .75) +
       geom_segment(data = means, aes(x = x,xend = x,y = lo,yend = hi), inherit.aes = FALSE,colour = width,linewidth = .78) +
       geom_point(data = means,aes(y = estimate),colour = width,size = 2.2) +
       labs(title = labels$title[i], subtitle = labels$label[i], y = labels$unit[i],
            x = if (i > 2L) "Normal P56−P14 change in log₂ ratio" else NULL) + axis_theme
}
control_range <- range_panel(1L)
page <- wrap_plots(c(list(control_range), lapply(2:4,range_panel)),ncol = 2) +
    plot_annotation(title = "Normal contact range predicts regional 5hmCG differences",
        subtitle = "The external reference compares healthy granule cells at P56 and P14. Range is the log₂ ratio of ≥10 Mb to 1–9 Mb cis contacts.",
        caption = paste("Each gray point is a megabase. Colored points show decile means, with 95% intervals across biological libraries.",
                        "Genotype × age is the adult minus early change in mutant − control. Each group has three Hi-C or four evoC libraries.",sep = "\n"),
        theme = page_theme)
ggsave(file.path(figures,"range.pdf"),page,width = 12.8,height = 8.7,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"range.pdf"),"\n")
