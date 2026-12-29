# 66_noncg/section_66t7_GST_gene_figure.R
# Why do the gene-level violin, profile and odds ratio use different GST groups?
# Unit  one gene, interval model or within-group mean and 95% interval
# Inputs  66s2 fits, 66t4–6 groups and measurements
# Outputs  figures/gene_comparisons.pdf and tables/legacy86/plot_data.rds
# Working directory  research/R. Rscript 66_noncg/section_66t7_GST_gene_figure.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
setDTthreads(1L)
base <- "66_noncg/tables/legacy62"
folder <- "66_noncg/tables/legacy86"
out <- "66_noncg/figures/gene_comparisons.pdf"
models <- fread(file.path(base,"models.tsv"))
components <- fread(file.path(base,"partition.tsv"))
gene <- fread(file.path(folder,"gene_matrix.tsv.gz"))
tests <- fread(file.path(folder,"profiles.tsv"))
population <- fread(file.path(folder,"violin.tsv"))
odds <- fread(file.path(folder,"cohort_sensitivity.tsv"))
ratio <- fread(file.path(folder,"ratio_partition.tsv"))
levels <- c("MeCP2 Up","MeCP2 Down","Not Significant")
palette <- c("MeCP2 Up" = "#be5926","MeCP2 Down" = "#6665a8","Not Significant" = "#697e8d")
ink <- "#163342"
style <- theme_minimal(base_size = 11) +
        theme(panel.grid.minor = element_blank(),plot.title = element_text(size = 12,face = "bold",color = ink),
             plot.subtitle = element_text(size = 10,color = "#455e6c"),
             legend.position = "bottom",legend.title = element_blank(),plot.margin = margin(12,14,9,12))
page <- theme(plot.title = element_text(face = "bold",size = 17,color = ink),
      plot.subtitle = element_text(size = 12,color = "#455e6c"),plot.caption = element_text(size = 10,hjust = 0),
      plot.margin = margin(12,14,12,14))

# 66t7.1  Recover all five historical panel datasets without combining cohorts
# C is concentration weighted. D starts with the earlier simple mean.
# The odds ratio in C referred to the separate any-peak set in 66t5.
models[, short := factor(model,levels = c("CG only","Chromatin only","Full (CG + Chromatin)"),
                       labels = c("CG only","Chromatin","Full"))]
components[, component := factor(component,levels = c("CG unique","Shared","Chromatin unique","Unexplained"))]
violin <- gene[is.finite(gb_log2fc),.(gene,gb_log2fc,weighted_status,simple_status,full_measured,
                       gb_signal_class,any_gain_without_mc,restricted)]
history <- population[version == "weighted"][match(levels,group)]
violin[, class := factor(weighted_status,levels = levels)]
marks <- c(k119ub_bw = "H2AK119ub",mc = "5mCG",hmc = "5hmCG",k27ac = "H3K27ac",k27me3 = "H3K27me3")
profiles <- tests[version == "simple" & mark %in% names(marks)]
profiles[, label := factor(marks[mark],levels = marks)]
profiles[, group := factor(group,levels = levels)]
stopifnot(nrow(profiles) == 15L,all(table(violin$class) == history$n),
         all(violin[any_gain_without_mc == TRUE,class] == "Not Significant"))
ratio[, component := factor(component,levels = c("K119ub unique","Shared","Ratio unique","Unexplained"))]
saveRDS(list(models = models,partition = components,violin = violin,profile = profiles,odds = odds,
        ratio = ratio,alternatives = population,all_profiles = tests),file.path(folder,"plot_data.rds"))
print(history)
print(odds[,.(definition,n_our,n_rest,odds,p)])

# 66t7.2  Keep the original panel order, with the two populations explicit
a <- ggplot(models,aes(type,r_squared,fill = short)) + geom_col(position = position_dodge(.8),width = .74) +
     geom_text(aes(label = sprintf("%.3f",r_squared)),position = position_dodge(.8),vjust = -.5,size = 3.1) +
     scale_fill_manual(values = c("#be5142","#7665ae","#53317a")) + coord_cartesian(ylim = c(0,.30)) +
     labs(title = "A    Peak-level regression",subtitle = "The first model of change uses 5mCG alone.",
          x = NULL,y = "In-sample GST R²") + style
partition <- components[version == "laboratory"]
b <- ggplot(partition,aes(type,fraction,fill = component)) + geom_col(width = .6) +
     scale_fill_manual(values = c("#be5142","#aeaeae","#7665ae","#e3e7e9")) +
     scale_y_continuous(labels = scales::label_percent()) +
     labs(title = "B    Historical predictor partition",
       subtitle = "The binding-level estimate associates 24.35% uniquely with chromatin.",
       x = NULL,y = "Fraction of variance") + style
odds_test <- odds[definition == "annotation"]
axis_labels <- c("GST gain","GST loss","Other or untested")
c <- ggplot(violin,aes(class,gb_log2fc,fill = class)) +
     geom_hline(yintercept = 0,linetype = 2,linewidth = .4) + geom_violin(scale = "width",alpha = .8) +
     geom_boxplot(width = .16,outlier.shape = NA,fill = "white") + scale_fill_manual(values = palette,guide = "none") +
     scale_x_discrete(labels = paste0(axis_labels,"\nn = ",format(history$n,big.mark = ",",trim = TRUE))) +
     coord_cartesian(ylim = c(history$low[1],history$high[1])) +
     labs(title = "C    Gene-body change by weighted GST group",
        subtitle = sprintf("The original OR %.2f used a separate set of %d genes. See page 2.",odds_test$odds,odds_test$n_our),
        x = NULL,y = "H2AK119ub log₂(mutant / control)") + style
offset <- position_dodge(.65)
d <- ggplot(profiles,aes(label,mean,color = group,group = group)) +
     geom_hline(yintercept = 0,linewidth = .35) +
     geom_linerange(aes(ymin = ci_lo,ymax = ci_hi),position = offset,linewidth = .65) +
     geom_point(position = offset,size = 2.4) +
     geom_text(aes(y = ci_hi+.06,label = sig),position = offset,size = 2.9) +
     scale_color_manual(values = palette,labels = axis_labels) +
     labs(title = "D    Mean changes with simple GST averaging",
       subtitle = "Earlier assignments. Asterisk denotes within-mark signed-rank q < 0.05.",
       x = NULL,y = "Mean change (mark-specific units)") + style
e <- ggplot(ratio[direction == "all"],aes(fraction,"",fill = component)) + geom_col(width = .48) +
     scale_fill_manual(values = c("#7665ae","#aeaeae","#be5142","#e3e7e9")) +
     scale_x_continuous(labels = scales::label_percent()) +
     labs(title = "E    Additive model of gene-level GST Fold",
         subtitle = "Unique H2AK119ub 7.304% and change ratio 0.017%. The latter printed as 0.0% after rounding.",
         x = "Fraction of GST variance across 12,149 genes",y = NULL) + style
history_page <- a + b + c + d + e + plot_layout(design = "AB\nCD\nEE",heights = c(1,1,.63)) +
    plot_annotation(title = "GST signal, chromatin and DNA measurements in the earlier report",
       subtitle = "Panels A–B use peaks. Panels C–E use different gene-level assignments. The gene comparisons are descriptive.",
       caption = "D uses log₂ fold for H2AK119ub, H3K27ac and H3K27me3, and fractions for DNA. Nominal intervals use mean ± 1.96 SE.",theme = page)

# 66t7.3  Show how the library-independent cohort choices affect the values
membership <- population[group != "Not Significant"]
membership[, label := factor(version,levels = c("simple","weighted","all_GST"),
                   labels = c("Mean","Weighted","All GST calls"))]
groups <- ggplot(membership,aes(label,n,fill = group)) +
      geom_col(position = position_dodge(.77),width = .72) +
      geom_text(aes(label = n),position = position_dodge(.77),vjust = -.4) +
      scale_fill_manual(values = palette,labels = c("GST gain","GST loss"),breaks = levels[1:2]) +
      scale_y_continuous(expand = expansion(mult = c(0,.15))) +
      labs(title = "Who enters a gain or loss group?",subtitle = "The first two columns require a significant gene 5mCG change.",
           x = NULL,y = "Genes with finite H2AK119ub") + style
odds[, label := factor(definition,levels = rev(c("annotation","jointly_tested_only","violin_gain_vs_other","nearest_weighted_tested")),
       labels = rev(c("Historical annotation","Any gain, tested only","Panel C gains","Nearest, tested only")))]
cohorts <- ggplot(odds,aes(odds,label)) + geom_point(size = 3,color = "#7665ae") +
      geom_text(aes(label = sprintf("%.2f   (%d genes)",odds,n_our)),hjust = -.1,size = 3.4) +
      geom_vline(xintercept = 1,linetype = 2) + coord_cartesian(xlim = c(0,17)) +
      labs(title = "Which contrast is the odds ratio testing?",subtitle = "The 356 annotation genes lie in the third group of panel C.",
           x = "Odds ratio for a positive gene-body H2AK119ub shift",y = NULL) + style
check <- components[type == "Differential" & component != "Unexplained"]
check[, label := factor(version,levels = c("laboratory","both_CG","5mCG_only"),
          labels = c("Historical","Both CG marks","5mCG only"))]
same <- ggplot(check,aes(label,fraction,fill = component)) + geom_col(width = .6) +
    scale_y_continuous(labels = scales::label_percent()) + scale_fill_manual(values = c("#be5142","#aeaeae","#7665ae")) +
    labs(title = "The two coherent CG baselines",subtitle = "Keep the same DNA terms in the CG-only and full models.",
          x = NULL,y = "Fraction of total GST variation") + style
split <- ratio[component != "Unexplained"]
split[, label := factor(direction,levels = c("all","higher_mc","lower_mc"),
             labels = c("All","Higher 5mCG","Lower 5mCG"))]
both <- ggplot(split,aes(label,fraction,fill = component)) + geom_col(width = .6) +
    scale_y_continuous(labels = scales::label_percent()) + scale_fill_manual(values = c("#7665ae","#aeaeae","#be5142")) +
    labs(title = "A positive ratio permits either direction",
        subtitle = "Both signs of 5mCG change occur when the denominator is −Δ5hmCG.",
        x = NULL,y = "Fraction of total GST variation") + style
alternatives <- ((groups | cohorts) / (same | both)) +
     plot_annotation(title = "How the earlier definitions affect interpretation",
        subtitle = "Grip2 moves from loss to gain when the same 16 peaks are weighted by concentration.",
        caption = "Any-gain, nearest-peak and mean-Fold questions differ. None of these tests identifies a physical recruitment mechanism.",theme = page)
# 66t7.4  Separate the units and show how many genes supplied each estimate
# The all-call alternative requires a measured GST association and drops
# the 5mCG gate. A gene with a missing summit is excluded in that branch.
separate <- tests[mark %in% names(marks)]
separate[, units := fcase(mark == "mc","5mCG (percentage points)",mark == "hmc","5hmCG (percentage points)",
        mark == "k119ub_bw","H2AK119ub (log₂ fold)",mark == "k27ac","H3K27ac (log₂ fold)",
        mark == "k27me3","H3K27me3 (log₂ fold)")]
separate[, multiplier := fifelse(mark %in% c("mc","hmc"),100,1)]
separate[, assignment := factor(version,levels = c("simple","weighted","all_GST"),
               labels = c("Simple, 5mCG gate","Weighted, 5mCG gate","Weighted, all measured GST"))]
separate[, group := factor(group,levels = levels)]
source("shared/precision.R")
write_precise(separate,file.path(folder,"profile_units.tsv"))
profiles_page <- ggplot(separate,aes(group,mean*multiplier,color = group)) +
      geom_hline(yintercept = 0,linetype = 2,linewidth = .35) +
      geom_linerange(aes(ymin = ci_lo*multiplier,ymax = ci_hi*multiplier),linewidth = .7) +
      geom_point(size = 2.6) +
      geom_label(aes(y = ci_hi*multiplier,label = sprintf("n = %d",n)),vjust = -.4,size = 3.1,
                 label.padding = grid::unit(.08,"lines"),linewidth = 0,fill = "white") +
      scale_color_manual(values = palette,labels = axis_labels) +
      scale_x_discrete(labels = c("Gain","Loss","Other")) +
      scale_y_continuous(expand = expansion(mult = c(.12,.26))) +
      facet_grid(units ~ assignment,scales = "free_y",switch = "y") +
      labs(title = "Which genes contribute to each measured change?",
           subtitle = "A significant nearest GST peak and the mean Fold determine direction. Each point shows one mean with a nominal 95% interval.",
           caption = "The 5mCG gate retains significant genes for classification. Other includes unmatched genes in the first two columns.",
           x = "GST assignment",y = NULL) +
      style + theme(strip.text.y.left = element_text(angle = 0,hjust = 1),panel.grid.major.x = element_blank(),
                plot.title = element_text(size = 17),panel.spacing = grid::unit(12,"pt"),legend.position = "none")
cairo_pdf(out,width = 14,height = 11,onefile = TRUE)
print(history_page)
print(alternatives)
print(profiles_page)
invisible(dev.off())
cat("Saved the historical panel inputs and comparisons in",out,"\n")
