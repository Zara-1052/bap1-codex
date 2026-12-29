# 35_partners/section_35h_contact_figure.R
# Does similarity among contacted DNA regions correspond to better prediction of RNA?
# Unit  a pair of equidistant neighbors, a promoter test or one adult Hi-C library
# Inputs  35d3, 35e3, 32k, 32m and 32n
# Outputs  35_partners/figures/physical_partners.pdf and tables/plot_*.tsv
# Working directory  research/R. Rscript 35_partners/section_35h_contact_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "35_partners/tables"
figures <- "35_partners/figures"
promoters <- "32_promoters/tables"
dir.create(figures,showWarnings = FALSE)
choice <- release_precision(fread(file.path(out,"choice_P13_ice_ctrl.tsv")))
covariance <- release_precision(fread(file.path(out,"partner_covariance.tsv")))
split <- release_precision(fread(file.path(promoters,"orientation_split_gain.tsv")))
libraries <- release_precision(fread(file.path(promoters,"orientation_by_sample.tsv")))
colours <- c(fraction = purple,total = green)
labels <- c(fraction = "Change in 5hmCG share",total = "Change in 5mCG + 5hmCG")

# 35h.1  Is the more frequently contacted side also the closer response? -
# The shifted control changes just the source of the contact direction.
# Keep estimates in percent here, with half credit for molecular ties.
cases <- c("twofold","twofold_100_200","twofold_225_500","twofold_525_1000",
           "twofold_1025_2000","twofold_similar_baseline","opposite_half_control")
row_names <- c("All distances","100–200 kb","225–500 kb","525 kb–1 Mb","1.025–2 Mb",
               "Similar control PC1","Shifted contacts")
a_data <- choice[subset %in% cases & outcome %in% names(colours),
          .(subset,outcome,triples,anchors,x = 100 * win_fraction,low = 100 * win_low,high = 100 * win_high)]
a_data[, y := 7L - match(subset,cases) + ifelse(outcome == "fraction",.209,-.209)]
a_data[, label := sprintf("%.1f%%",x)]
write_precise(a_data,file.path(out,"plot_closer.tsv"))
print(a_data[subset == "twofold"])
a <- ggplot(a_data,aes(x,y,colour = outcome)) +
    geom_vline(xintercept = 50,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = low,xend = high,yend = y),linewidth = .65) + geom_point(size = 2.6) +
    geom_text(aes(label = label),x = 62.1,hjust = 1,size = 3,show.legend = FALSE) +
    scale_colour_manual(values = colours,labels = labels) +
    scale_x_continuous(limits = c(49.2,62.4),breaks = seq(50,60,2),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.55,6.55),breaks = 6:0,labels = row_names,expand = c(0,0)) +
    labs(title = "A   Which partner has the closer DNA response?",
         subtitle = "2,601,998 twofold comparisons at 84,721 early control anchors",
         x = "More frequently contacted partner is closer (%)",y = NULL) + axis_theme

# 35h.2  Compare the two covariances using one common denominator ---------
adjustments <- c("unadjusted","early_state","RNA","chromatin","chromatin_RNA","all","sex_interaction")
descriptions <- c("Unadjusted","Early chromatin state","RNA","Chromatin","Chromatin and RNA",
                  "Also early CG, PC1 and marks","Sex interaction")
b_data <- covariance[subset == "twofold" & adjustment %in% adjustments & outcome %in% names(colours),
                 .(adjustment,outcome,x = scaled_gain,low = gain_low,high = gain_high)]
b_data[, y := 7L - match(adjustment,adjustments) + ifelse(outcome == "fraction",.209,-.209)]
b_data[, label := effect_label(x,3L)]
write_precise(b_data,file.path(out,"plot_covariance.tsv"))
b <- ggplot(b_data,aes(x,y,colour = outcome)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = low,xend = high,yend = y),linewidth = .65) + geom_point(size = 2.6) +
    geom_text(aes(label = label),x = .312,hjust = 1,size = 3,show.legend = FALSE) +
    scale_colour_manual(values = colours,labels = labels) +
    scale_x_continuous(limits = c(-.01,.316),breaks = seq(0,.25,.05),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.55,6.55),breaks = 6:0,labels = descriptions,expand = c(0,0)) +
    labs(title = "B   Adjustment weakens the association",
         subtitle = "Each DNA batch serves once as the anchor and once as the partner.",
         x = "Excess covariance scaled by pooled variability",y = NULL) + axis_theme

# 35h.3  Ask a different question at gene promoters -----------------------
# Each comparison holds out entire chromosomes. Distinguish changes
# in predictive accuracy from within-gene contact asymmetry below.
terms <- c("preference","remodeling","both","split","body")
effects <- list()
for (study in c("full","reserved")) {
    file <- paste0("improvement_main_",study,"_ridge.tsv")
    increments <- release_precision(fread(file.path(promoters,"models",file)))
    base <- increments[model1 == "linear" & model2 %in% terms]
    x <- rbind(cbind(base,phase = study),split[phase == study & model1 == "base" & model2 == "split"])
    stopifnot(nrow(x) == 5L,setequal(x$model2,terms))
    effects[[study]] <- x[, .(phase,model1,model2,n,x = delta_q2,low = p025,high = p975)]
}
c_data <- rbindlist(effects)
c_data[, y := 5L - match(model2,terms) + ifelse(phase == "full",.19,-.19)]
c_data[, label := effect_label(x,4L)]
write_precise(c_data,file.path(out,"plot_promoters.tsv"))
c_names <- c("Contact preference","Contact change","Both contact terms","Inside vs outside gene","Gene-body chromatin")
c_plot <- ggplot(c_data,aes(x,y,colour = phase)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = low,xend = high,yend = y),linewidth = .65) + geom_point(size = 2.6) +
    geom_text(aes(label = label),x = .148,hjust = 1,size = 3,show.legend = FALSE) +
    scale_colour_manual(values = c(full = blue,reserved = rust),labels = c("All 19 chromosomes","Five reserved chromosomes")) +
    scale_x_continuous(limits = c(-.009,.152),breaks = seq(0,.1,.025),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.53,4.53),breaks = 4:0,labels = c_names,expand = c(0,0)) +
    labs(title = "C   Measured contacts add little to RNA prediction",
         subtitle = "The baseline includes local chromatin and nearby activity.",
         x = "Gain in held-out Q²",y = NULL) + axis_theme

# 35h.4  Inspect adult contact preference inside the gene body -----------
# Require both windows to lack a candidate center or a transcript
# start neighborhood. Plot the three Hi-C observations in each group.
points <- libraries[scheme == "ice" & width == 3L & definition == "quiet"]
points[, group := sub("_M.*","",sample)]
setorder(points,group,quintile,sample)
points[, center := quintile + ifelse(group == "ctrl",-.145,.145)]
points[, x := center + c(-.055,0,.055),by = .(group,quintile)]
averages <- points[, .(mean = mean(log_ratio),n = n[1L],samples = .N),by = .(group,quintile,center)]
counts <- averages[group == "ctrl"][order(quintile)]
stopifnot(nrow(points) == 30L,all(averages$samples == 3L),sum(counts$n) == 1031L)
write_precise(points,file.path(out,"plot_libraries.tsv"))
write_precise(averages,file.path(out,"plot_library_means.tsv"))
d_plot <- ggplot(points,aes(x,log_ratio,colour = group)) +
    geom_segment(data = averages,aes(x = center - .12,xend = center + .12,y = mean,yend = mean),
                 colour = ink,linewidth = .45,inherit.aes = FALSE) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = c(ctrl = blue,mut = rust),labels = c("Control library","Mutant library")) +
    scale_x_continuous(breaks = 1:5,labels = paste0(1:5," (",counts$n,")")) +
    scale_y_continuous(limits = c(.394,.61),breaks = seq(.4,.6,.05),expand = c(0,0)) +
    labs(title = "D   Gene-body contact preference tracks RNA change",
         subtitle = "Adult Hi-C for 1,031 genes with quiet partner windows",
         x = "Adult RNA change quintile, low to high (genes)",y = "Mean log₂ contact ratio\ngene body / upstream") + axis_theme
top <- (a | b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
page <- (top / (c_plot | d_plot)) + plot_layout(heights = c(1.12,1)) +
    plot_annotation(title = "Contact partners share a regional DNA response to Bap1 loss",
        subtitle = "P13 control Hi-C   ·   Adult DNA changes at partners 100 kb to 2 Mb away   ·   Adult RNA from 14 nuclear libraries",
        caption = paste("A–C show 95% chromosome bootstrap ranges. A averages over distances per anchor. The shifted control moves contacts half a chromosome.",
             "B reverses the male contrast for the sex interaction. C uses 10,324 genes including 2,841 on the reserved chromosomes.",sep = "\n"),
        theme = page_theme)
ggsave(file.path(figures,"physical_partners.pdf"),page,width = 14.7,height = 9.8,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"physical_partners.pdf"),"and five plotting tables\n")
