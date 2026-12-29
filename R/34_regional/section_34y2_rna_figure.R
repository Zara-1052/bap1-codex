# 34_regional/section_34y2_rna_figure.R
# How much of the compartment association is shared with nuclear RNA?
# Unit  a held-chromosome test, one adult DNA pair or a partial correlation
# Inputs  34o2 weighted samples and 34r3, 34r4, 34s3, 34s4b comparisons
# Outputs  34_regional/figures/rna_axes.pdf and tables/rna_plot_*.tsv
# Working directory  research/R. Rscript 34_regional/section_34y2_rna_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "34_regional/tables"
figures <- "34_regional/figures"
dir.create(figures,showWarnings = FALSE)
read_result <- function(name) release_precision(fread(file.path(out,paste0(name,".tsv"))))
ablation <- read_result("rna_ablation_gains")
baseline <- read_result("balance_samples")
matched <- read_result("balance_RNA_samples")
base_effect <- read_result("balance_effects")
rna_effect <- read_result("balance_RNA_effects")
masked <- read_result("rna_adjust_gains")
precision <- read_result("rna_precision")
colours <- c(PC1 = purple,ub = green)
signal_names <- c(PC1 = "ΔPC1 with Δ5hmCG share",ub = "ΔH2AK119ub rank with Δ(5mCG + 5hmCG)")

# 34y2.1  How much does PC1 add after each set of RNA measurements? ------
# Plot only models that differ by adding PC1. All share the same full
# 25 kb support. The segments show the chromosome bootstrap intervals.
terms <- c("base","base_level","base_local","base_gene","base_near","base_adult","base_allRNA")
terms_label <- c("No RNA","Adult levels only","Local RNA","Gene RNA","Nearby RNA","All adult RNA","All RNA and ages")
panel_a <- ablation[cohort == "all" & outcome == "fraction" & model2 == paste0(model1,"_PC")]
panel_a <- panel_a[match(terms,model1)]
stopifnot(!anyNA(panel_a),all(panel_a$model1 == terms))
panel_a[, c("y","term","label") := .(6:0,terms_label,effect_label(delta_q2,3L))]
write_precise(panel_a,file.path(out,"rna_plot_terms.tsv"))
a <- ggplot(panel_a,aes(delta_q2,y)) +
    geom_vline(xintercept = 0,colour = text_alt,linetype = "dotted") +
    geom_segment(aes(x = p025,xend = p975,yend = y),linewidth = .7,colour = purple) +
    geom_point(size = 2.8,colour = purple) + geom_text(aes(label = label),x = .079,hjust = 1,colour = purple,size = 3.1) +
    scale_x_continuous(limits = c(-.002,.08),breaks = seq(0,.06,.02),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.6,6.6),breaks = 6:0,labels = terms_label,expand = c(0,0)) +
    labs(title = "A   Does PC1 improve prediction of the 5hmCG share?",
         subtitle = "All models include other chromatin terms and the same 87,797 bins.",
         x = "Gain in held-out Q² from adding ΔPC1",y = NULL) + axis_theme

# 34y2.2  Reconstruct the four sex-by-batch contrasts in each model ------
# In each DNA pool, subtract the mean at low PC1 shift from the mean at
# high shift. Now compare mutants to controls within each sex and batch.
modes <- c("baseline","rna_level","rna","rna_markchanges")
mode_labels <- c("Starting state","+ RNA levels","+ RNA changes","+ Other mark changes")
setnames(baseline,"genotype","condition")
matched[, contrast := high - low]
both <- rbindlist(list(baseline,matched),fill = TRUE)
pairs <- both[test == "P_within_U5" & outcome == "hmc" & mode %in% modes]
stopifnot(!anyDuplicated(pairs,by = c("mode","sex","batch","condition")))
points <- dcast(pairs,mode + sex + batch ~ condition,value.var = "contrast")
points[, diff := mut - ctrl]
points[, y := 4L - match(mode,modes) + .18 - (seq_len(.N) - 1L)*.12,by = mode]
observed <- rbindlist(list(base_effect,rna_effect),fill = TRUE)[
    test == "P_within_U5" & outcome == "hmc" & mode %in% modes, .(mode,contrast)]
observed[, c("y","label") := .(4L - match(mode,modes),effect_label(contrast))]
direct <- points[, .(paired = mean(diff),n = .N),by = mode]
check <- merge(direct,observed,by = "mode")
stopifnot(all(check$n == 4L),max(abs(check$paired - check$contrast)) < 1e-6)
print(check)
write_precise(points,file.path(out,"rna_plot_paired.tsv"))
write_precise(observed,file.path(out,"rna_plot_means.tsv"))
b <- ggplot(points,aes(diff,y)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(data = observed,aes(x = contrast,xend = contrast,y = y - .28,yend = y + .28),
                 colour = ink,linewidth = .7,inherit.aes = FALSE) +
    geom_point(aes(shape = sex,fill = factor(batch)),colour = "white",stroke = .45,size = 3.2) +
    geom_text(data = observed,aes(y = y,label = label),x = 1.43,hjust = 1,
              colour = ink,size = 3.1,inherit.aes = FALSE) +
    scale_shape_manual(values = c(female = 21,male = 24)) + scale_fill_manual(values = c("1" = blue,"2" = rust)) +
    scale_y_continuous(limits = c(-.53,3.53),breaks = 3:0,labels = mode_labels,expand = c(0,0)) +
    scale_x_continuous(limits = c(-.03,1.45),breaks = seq(0,1.25,.25),expand = c(0,0)) +
    labs(title = "B   5hmCG at similar high H2AK119ub change",
         subtitle = "Highest minus lowest ΔPC1 fifth. The vertical bar marks the mean.",
         x = "Difference in mutant effect (percentage points)",y = NULL,
         caption = "Circles show females and triangles show males. Blue marks batch 1 and orange marks batch 2.") +
    axis_theme + theme(legend.position = "none",plot.caption = element_text(size = 8.5,colour = text_alt))

# 34y2.3  Does the gain persist when excluding accessible sites? ----------
# The last row keeps all CpGs but excludes gene overlaps and regions
# with any assigned adult nuclear RNA fragments.
cohorts <- c("all","no_ATAC","no_ATAC_remeasure_U","unmeasured_gap")
cohort_names <- c("All","DNA masked","DNA and H2AK119ub masked","No gene, no reads")
panel_c <- masked[cohort %in% cohorts & ((outcome == "fraction" & model1 == "base_RNA") |
                                            (outcome == "total" & model1 == "base_RNA_P_noU"))]
panel_c[, predictor := ifelse(outcome == "fraction","PC1","ub")]
panel_c[, y := 4L - match(cohort,cohorts) + ifelse(predictor == "PC1",.146,-.146)]
panel_c[, label := effect_label(delta_q2,3L)]
populations <- paste(cohort_names, formatC(panel_c[match(cohorts,cohort),n],format = "d",big.mark = ","))
write_precise(panel_c,file.path(out,"rna_plot_masking.tsv"))
c_plot <- ggplot(panel_c,aes(delta_q2,y,colour = predictor)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = p025,xend = p975,yend = y),linewidth = .7) + geom_point(size = 2.8) +
    geom_text(aes(label = label),x = .057,hjust = 1,size = 3.1,show.legend = FALSE) +
    scale_colour_manual(values = colours,labels = signal_names) +
    scale_x_continuous(limits = c(-.002,.0585),breaks = seq(0,.04,.01),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.47,3.47),breaks = 3:0,labels = populations,expand = c(0,0)) +
    labs(title = "C   Prediction away from ATAC peaks",
        subtitle = "The mask includes each full ATAC peak and 2 kb on either side.",
        x = "Gain in held-out Q² after RNA adjustment",y = NULL) + axis_theme

# 34y2.4  Does limited RNA precision explain the remaining correlation? --
# The lines span seven estimates obtained by leaving out one RNA pair.
# The points show partial correlations calculated with all seven pairs.
options <- data.table(design = c("none","spatial_level","spatial","spatial"),
    RNA = c("before_RNA","measured","measured","cross_pair"),
    level = c("No RNA","Levels only","Levels and changes","Precision adjustment"),row = 3:0)
selected <- merge(precision,options,by = c("design","RNA"))
panel_d <- selected[, .(estimate = partial_r[omit == "none"],
    low = min(partial_r[startsWith(omit,"pair")]), high = max(partial_r[startsWith(omit,"pair")]),
    n = sum(startsWith(omit,"pair"))),by = .(predictor,design,RNA,level,row)]
stopifnot(all(panel_d$n == 7L))
panel_d[, y := row + ifelse(predictor == "PC1",.146,-.146)]
panel_d[, label := effect_label(estimate,3L)]
write_precise(panel_d,file.path(out,"rna_plot_precision.tsv"))
d_plot <- ggplot(panel_d,aes(estimate,y,colour = predictor)) +
    geom_vline(xintercept = 0,linetype = "dotted",colour = text_alt) +
    geom_segment(aes(x = low,xend = high,yend = y),linewidth = .7) + geom_point(size = 2.8) +
    geom_text(aes(label = label),x = .43,hjust = 1,size = 3.1,show.legend = FALSE) +
    scale_colour_manual(values = colours,labels = signal_names) +
    scale_x_continuous(limits = c(-.006,.435),breaks = seq(0,.3,.1),expand = c(0,0)) +
    scale_y_continuous(limits = c(-.47,3.47),breaks = 3:0,labels = options$level,expand = c(0,0)) +
    labs(title = "D   Allowing for imprecise RNA measurements",
        subtitle = "Seven age- and sex-matched RNA pairs supply independent contrasts.",
        x = "Partial Pearson correlation",y = NULL) + axis_theme
bottom <- (c_plot | d_plot) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
page <- ((a | b) / bottom) + plot_annotation(
    title = "The compartment association weakens after accounting for nuclear RNA change",
    subtitle = "Adult cerebellum   ·   Mutant minus control   ·   25 kb autosomal bins   ·   Positive ΔPC1 points toward A",
    caption = paste("A and C show 95% chromosome bootstrap ranges. C includes RNA in all comparisons.",
        "D shows the range after omitting each pair. Precision adjustment uses cross-products between distinct RNA pairs.",sep = "\n"),
    theme = page_theme)
ggsave(file.path(figures,"rna_axes.pdf"),page,width = 14.8,height = 9.5,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"rna_axes.pdf"),"with five plotting tables\n")
