# 34_regional/section_34y3_mark_figure.R
# Do strong unadjusted interactions distinguish H3K36me2 from related covariates?
# Unit  a region group, a matched pair of DNA pools or a four-group contrast
# Inputs  34v2–3, 34w1–2 and 34x2 regional and specimen-level estimates
# Outputs  34_regional/figures/k36_context.pdf and tables/k36_plot_*.tsv
# Working directory  research/R. Rscript 34_regional/section_34y3_mark_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "34_regional/tables"
figures <- "34_regional/figures"
dir.create(figures, showWarnings = FALSE)
read_result <- function(name) release_precision(fread(file.path(out,name)))
grid <- read_result("k36_grid.tsv")
samples <- read_result("k36_three_samples.tsv.gz")
trends <- read_result("k36_three.tsv")
unmatched <- read_result("k36_unadjusted.tsv")
balanced <- read_result("k36_balance_effects.tsv")

# 34y3.1  Compare responses at fixed mark fifths --------------------------
# K is pooled H3K36me2 level. U is mutant minus control H2AK119ub.
# CAC lacks four positions under the 50-site requirement. The mean and
# count in each cell use the support of that particular measurement.
measurements <- c("adult_total_response","all_CAC_diff","adult_gst_response")
titles <- c("A   5mCG + 5hmCG","B   Protected CAC","C   MeCP2-GST signal")
units <- c("evoC percentage points","EM-seq percentage points","Percentile points")
limits <- c(3,3.5,13)
cells <- grid[spec == "pooled" & outcome %in% measurements]
cells[, maximum := limits[match(outcome,measurements)]]
cells[, text := ifelse(abs(mean) > .57 * maximum,"white",ink)]
cells[, label := effect_label(mean)]
cells[outcome == "adult_gst_response",label := effect_label(mean,1L)]
cells[, bins := formatC(count,format = "d",big.mark = ",")]
write_precise(cells,file.path(out,"k36_plot_cells.tsv"))
heatmap <- function(i) {
    x <- cells[outcome == measurements[i]]
    bound <- limits[i]
    ggplot(x,aes(u,k)) + geom_tile(aes(fill = mean),colour = "white",linewidth = .5) +
        geom_text(aes(y = k + .085,label = label,colour = text),fontface = "bold",size = 3.5) +
        geom_text(aes(y = k - .223,label = bins,colour = text),size = 2.7) +
        scale_colour_identity() +
        scale_fill_gradientn(colours = ramp,limits = c(-bound,bound),breaks = c(-bound,0,bound),
                oob = scales::squish,guide = guide_colourbar(barwidth = 9,barheight = .5)) +
        scale_x_continuous(breaks = 1:5,expand = c(0,0)) + scale_y_continuous(breaks = 1:5,expand = c(0,0)) +
        labs(title = titles[i],subtitle = paste(units[i]," · ",formatC(sum(x$count),format = "d",big.mark = ","),"bins"),
             x = "H2AK119ub change quintile",y = if (i == 1L) "H3K36me2 level quintile" else NULL) +
        axis_theme + theme(plot.title.position = "panel")
}
a <- heatmap(1L)
b <- heatmap(2L)
c_plot <- heatmap(3L)

# 34y3.2  Within high K and high U, compare the five PC1 changes ---------
# One point is the difference between mutant and control pools of the
# same sex and batch. The three horizontal offsets keep the chemistry
# channels separate. Each line uses the mean of the four pair effects.
selected <- samples[k == 5L & u == 5L & outcome %in% names(cg_labels)]
stopifnot(!anyDuplicated(selected,by = c("p","outcome","sex","batch","condition")))
pairs <- dcast(selected,p + outcome + sex + batch ~ condition,value.var = "level")
offset <- c(mc = -.13,hmc = 0,total = .13)
pairs[, change := mut - ctrl]
pairs[, x := p + offset[outcome] + c(-.039,-.013,.013,.039),by = .(p,outcome)]
means <- pairs[, .(change = mean(change),replicates = .N),by = .(p,outcome)]
means[, x := p + offset[outcome]]
expected <- trends[k == 5L & u == 5L][order(p)]
stopifnot(all(means$replicates == 4L))
for (label in names(cg_labels)) {
    estimate <- means[outcome == label][order(p),change]
    stopifnot(max(abs(estimate - expected[[paste0("adult_",label,"_response")]])) < 1e-6)
}
means[, n := expected$bins[match(p,expected$p)]]
write_precise(pairs,file.path(out,"k36_plot_paired.tsv"))
write_precise(means,file.path(out,"k36_plot_means.tsv"))
labels <- paste0(1:5,"\n(",formatC(expected$bins,format = "d",big.mark = ","),")")
d_plot <- ggplot(pairs,aes(x,change,colour = outcome)) +
    geom_hline(yintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_line(data = means,linewidth = .65) + geom_point(size = 1.9) +
    scale_colour_manual(values = cg_colours,limits = names(offset),labels = cg_labels[names(offset)]) +
    scale_x_continuous(limits = c(.56,5.44),breaks = 1:5,labels = labels,expand = c(0,0)) +
    scale_y_continuous(limits = c(-2.85,5.6),breaks = seq(-2,4,2),expand = c(0,0)) +
    labs(title = "D   Compartment shift within the high-high group",
         subtitle = paste(formatC(sum(expected$bins),format = "d",big.mark = ","),"bins in the highest fifth on both axes"),
         x = "ΔPC1 quintile   (toward B → toward A) and bin count",y = "Change (percentage points)") + axis_theme

# 34y3.3  Compare joint matching with raw contrasts on extreme thirds -----
# The extreme fifths do not support the fuller matching designs. Keep
# the same third-based exposure and context definitions for all rows.
responses <- c("adult_total_response","all_CAC_diff")
stages <- c("raw","sequence","history","changes","extended")
stage_names <- c("Unadjusted","Sequence, PC1 and H2AK119ub","+ Chromatin, RNA and early CG",
                 "+ Measured changes","+ Quadratic terms")
before <- unmatched[n_quantiles == 3L & outcome %in% responses, .(balance = "raw",outcome,
                    estimate = value,low,high)]
after <- balanced[n_quantiles == 3L & mark == "pooled" & balance %in% stages & outcome %in% responses,
                    .(balance,outcome,estimate = interaction,low = chrom_low,high = chrom_high)]
comparisons <- rbind(before,after)
comparisons[, y := 5L - match(balance,stages) + ifelse(outcome == responses[1],.155,-.155)]
comparisons[, label := effect_label(estimate)]
print(comparisons)
write_precise(comparisons,file.path(out,"k36_plot_balance.tsv"))
e_plot <- ggplot(comparisons,aes(estimate,y,colour = outcome)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = low,xend = high,yend = y),linewidth = .65) + geom_point(size = 2.6) +
    geom_text(aes(label = label),x = 3.68,hjust = 1,size = 3,show.legend = FALSE) +
    scale_colour_manual(values = setNames(c(ink,green),responses),limits = responses,
                        labels = c("5mCG + 5hmCG","Protected CAC")) +
    scale_x_continuous(limits = c(-.69,3.73),breaks = seq(-.5,2.5,.5),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.53,4.52),breaks = 4:0,labels = stage_names,expand = c(0,0)) +
    labs(title = "E   Interaction after balancing four groups",
         subtitle = "High minus low H2AK119ub change at high vs low H3K36me2",
         x = "Difference in contrasts (percentage points)",y = NULL) + axis_theme
page <- ((a | b | c_plot) / (d_plot | e_plot)) + plot_layout(heights = c(1.19,1)) +
    plot_annotation(title = "H3K36me2 marks where H2AK119ub gains accompany larger DNA changes",
      subtitle = "Adult cerebellum   ·   Mutant minus control   ·   25 kb bins   ·   H3K36me2 ranks averaged over both genotypes",
      caption = paste("A–C show means and bin counts on separate color scales. D shows four paired DNA contrasts per PC1 group.",
      "E compares extreme thirds. Lines are 95% chromosome bootstrap ranges. The extreme fifths had too little support for the full adjustment.",sep = "\n"),
      theme = page_theme)
ggsave(file.path(figures,"k36_context.pdf"),page,width = 14.2,height = 10.2,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"k36_context.pdf"),"and four plotting tables\n")
