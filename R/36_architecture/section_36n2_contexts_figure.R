# 36_architecture/section_36n2_contexts_figure.R
# Does the developmental difference extend beyond long coding genes?
# Unit  a 5hmCG, 5mCG or classified-sum interaction in matched region pairs
# Inputs  36h4b exact thresholds and 36h4 original masks for comparison
# Outputs  36_architecture/figures/{contexts.pdf,contexts_original.pdf}
#          and 36_architecture/tables/contexts_plot.tsv
# Working directory  research/R. Rscript 36_architecture/section_36n2_contexts_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
figures <- "36_architecture/figures"
dir.create(figures, showWarnings = FALSE)
source <- list(original = "within_regions.tsv", corrected = "within_exact.tsv")
selected <- c("all","outside","coding","long","intergenic","remote","follow","follow_small","small")
labels <- c("All shared dyads","Away from peaks and islands","Inside coding genes","Inside long coding genes",
            "Intergenic, away from peaks","Far from all genes and peaks","Both PC1 trends agree",
            "Also small genotype shifts","All small PC1 shifts")
marks <- c("hmc","mc","total")
titles <- c("5hmCG","5mCG","Classified sum")
palette <- c(purple,green,rust)

# 36n2.1  Display biological and genomic uncertainty separately -----------
# Both intervals condition on the selection. Chromosome resampling
# addresses genomic support. Library intervals use the measured pools.
estimates <- lapply(source, function(file) {
    data <- after_export(fread(file.path(out,file)))
    data <- data[contrast == "interaction" & mask %in% selected & measure %in% marks]
    data[, `:=`(row = length(selected) - match(mask, selected),
               label = paste0(labels[match(mask, selected)], "    ", pairs))]
    data
})
combined <- rbindlist(estimates, idcol = "version")
write_precise(combined,file.path(out,"contexts_plot.tsv"))
print(combined[measure == "hmc" & row < 3, .(version,mask,pairs,sites,estimate,lo,hi,chr_lo,chr_hi)])

# 36n2.2  Keep the original figure separate from the exact comparison -----
profile_plot <- function(x, k) {
    panel <- x[measure == marks[k]][order(-row)]
    ggplot(panel, aes(estimate, row)) +
       geom_hline(yintercept = c(6.5,2.5), colour = "#d8e2e6", linewidth = .5) +
       geom_vline(xintercept = 0, colour = text_alt, linetype = "dotted") +
       geom_segment(aes(x = chr_lo, xend = chr_hi, yend = row), linewidth = .65, colour = text_alt) +
       geom_segment(aes(x = lo, xend = hi, yend = row), linewidth = 1.7, colour = palette[k]) +
       geom_point(size = 2.6, colour = palette[k]) +
       scale_y_continuous(limits = c(-.5,8.5), breaks = 8:0, labels = if (k == 1L) panel$label else NULL) +
       scale_x_continuous(n.breaks = 4) +
       labs(title = titles[k], x = "Genotype × age (points)", y = NULL) + axis_theme
}
for (name in c("corrected","original")) {
    page <- wrap_plots(lapply(1:3, function(k) profile_plot(estimates[[name]],k)), nrow = 1L) +
        plot_annotation(title = "The 5hmCG difference extends beyond coding genes",
          subtitle = if (name == "corrected") "Exact PC1 thresholds applied to the last three rows" else
                                             "Historical comparison with floating-point thresholds in the last three rows",
          caption = paste("Counts give pairs with ≥100 common dyads per arm. Thick lines show 95% library intervals. Thin lines resample chromosomes.",
                  "The two PC1 trends must follow normal development in both genotypes. A small shift has |mutant − control| < 0.1 at each age.",
                  "The vertical dotted line marks zero percentage points. Each effect is the change with age in the genotype difference between gains and losses.",sep = "\n"),
          theme = page_theme)
    path <- file.path(figures, if (name == "corrected") "contexts.pdf" else "contexts_original.pdf")
    ggsave(path,page,width = 13.4,height = 6.1,device = cairo_pdf,bg = "white")
    cat("Saved",path,"\n")
}
