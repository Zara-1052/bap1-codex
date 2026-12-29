# 14_perturbations/section_14j_response_figures.R
# Which conclusions about perturbations and maturation survive adjustment?
# Unit    A library contrast, correlation across genes or gene-specific estimate
# Inputs  14b,c and 14f-h tables
# Outputs 14_perturbations/figures/14j_*.pdf and tables/plot_*.tsv
# From research/R in mariner_env run   Rscript 14_perturbations/section_14j_response_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/formats.R")
out <- "14_perturbations/tables"
fig <- "14_perturbations/figures"
dir.create(fig,recursive = TRUE,showWarnings = FALSE)
read_table <- function(file) read.delim(file.path(out,file),quote = "",na.strings = c("","NA"))
write_plot <- function(d,label) {
  readr::write_tsv(d,file.path(out,paste0("plot_",label,".tsv")),num_threads = 1,na = "")
  cat(label,nrow(d),"rows\n")
}
stage_labels <- c(adult = "Adult genomic counts",adult_salmon = "Adult Salmon",p12 = "P11–12 Salmon")
stage_colours <- c(adult = "#285E83",adult_salmon = "#77A6C4",p12 = "#B86616")
offset <- c(adult = .23,adult_salmon = 0,p12 = -.23)
gain_labels <- c(etv1_gain_minus_loss = "Etv1 (FANS)",brd4_gain_minus_loss = "Brd4 (TRAP)",
                 top1_2b_gain_minus_loss = "Top1/2b (FANS)")
loss_labels <- c(brd4_loss_only_minus_etv1_loss_only = "Brd4-only minus\nEtv1-only loss",
                 brd4_long_loss_minus_etv1_long_loss = "Brd4 minus Etv1\nlong-loss genes")

# 14j.1  Compare the original and locus-verified assignments on equal axes
# Scores here match by length, expression, normal maturation and specificity.
# The numbers of genes on common support are available in the 14h tables.
forest_rows <- function(d,labels) {
  rows <- filter(d,contrast %in% names(labels))
  stopifnot(nrow(rows) == 3L * length(labels))
  rows$display <- gsub("\n"," ",unname(labels[rows$contrast]), fixed = TRUE)
  rows$y <- length(labels) - match(rows$contrast,names(labels)) + unname(offset[rows$stage])
  rows
}
contrast_plot <- function(points,labels,title,x_label) {
  ggplot(points,aes(mut_minus_ctrl,y,colour = stage)) +
    geom_vline(xintercept = 0,colour = "grey60",linetype = 2) +
    geom_errorbar(aes(xmin = ci_low,xmax = ci_high),orientation = "y",width = .11) +
    geom_point(size = 2.3) +
    scale_colour_manual(values = stage_colours,breaks = names(stage_labels),labels = stage_labels,name = NULL) +
    scale_y_continuous(breaks = rev(seq_along(labels)-1L),labels = unname(labels),
                       limits = c(-.55,length(labels)-.45)) +
    labs(title = title,x = x_label,y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.y = element_blank(),plot.title = element_text(face = "bold",size = 11))
}
versions <- c(verified = "_verified",historical = "")
for (version in names(versions)) {
  measures <- read_table(paste0("specificity_adjusted_library_models",versions[[version]],".tsv")) %>%
    filter(matching == "plus_normal_specificity")
  gains <- forest_rows(measures,gain_labels)
  losses <- forest_rows(measures,loss_labels)
  write_plot(bind_rows(gains,losses),paste0("matched_",version))
  a <- contrast_plot(gains,gain_labels,"A   Published gains minus losses","Mutant minus control score (log2)")
  b <- contrast_plot(losses,loss_labels,"B   Direct comparison of loss panels","Mutant minus control contrast (log2)") +
    coord_cartesian(xlim = c(-.78,.12))
  label <- if (version == "verified") "M11 assignments with locus agreement" else "Historical M10 assignments"
  panel <- (a | b) + plot_layout(guides = "collect",widths = c(1,1.15)) +
    plot_annotation(title = label,subtitle = "Matched for gene length, expression, normal developmental change and granule specificity.") &
    theme(legend.position = "bottom")
  ggsave(file.path(fig,paste0("14j_matched_",version,".pdf")),panel,
         width = 11.6,height = 4.4,device = cairo_pdf)
}

# 14j.2  Keep population correlations separate from individual RNA scores
# The left intervals resample genomic blocks. The right intervals use mice.
normal_labels <- c(P7_diff2_vs_GCP = "P7 differentiating vs progenitor",
                   P14_defined_vs_diff2 = "P14 defined vs differentiating",
                   P14_vs_P7_all = "P14 vs P7 all granule",
                   adult_vs_P14_defined = "Adult vs P14 defined granule")
score_labels <- c(setNames(c("P7 differentiation","P14 differentiation","P14 vs P7 all granule",
                             "Adult vs P14 defined"),paste0(names(normal_labels),"_abs0.585")),
                  zhao_selected_d8_minus_d4 = "Zhao day 8 vs day 4")
correlations <- read_table("sepp_bap1_correlations.tsv") %>%
  filter(min_bap1_ctrl == 10,min_cpm_both == 1) %>%
  rename(mut_minus_ctrl = pearson,ci_low = pearson_low,ci_high = pearson_high) %>% forest_rows(normal_labels)
scores <- read_table("normal_library_models.tsv") %>% filter(matching == "length_baseline") %>%
  forest_rows(score_labels)
write_plot(rename(correlations,pearson = mut_minus_ctrl),"normal_correlations")
write_plot(scores,"normal_scores")
a <- contrast_plot(correlations,normal_labels,"A   Association across genes","Pearson r with the normal change")
b <- contrast_plot(scores,score_labels,"B   Matched scores by animal","Mutant minus control score (log2)")
maturation <- (a | b) + plot_layout(guides = "collect",widths = c(1,1.15)) +
  plot_annotation(title = "Alignment with independent normal granule development",
                  subtitle = "Negative values indicate relative attenuation. Intervals use 5 Mb blocks in A and animal-level fits in B.") &
  theme(legend.position = "bottom")
ggsave(file.path(fig,"14j_maturation.pdf"),maturation,width = 12.4,height = 5,device = cairo_pdf)

# 14j.3  Display individual estimates, including the tails of each distribution
# Reproduce the initial M10 display and show the corresponding corrected
# memberships separately. Use a Gaussian kernel on 100 evenly spaced points
# from the minimum to the maximum, with Scott's n^(-1/5) bandwidth factor.
effects <- read_table("bap1_effects.tsv.gz")
external <- data.frame(panel = c("etv1","etv1","brd4","brd4","top1_2b","top1_2b","etv1_loss","brd4_loss"),
                       side = c("loss","gain","loss","gain","loss","gain","loss","loss"),
                       label = c("Etv1\ndown","Etv1\nup","Brd4\ndown","Brd4\nup","Top1/2b\ndown",
                                 "Top1/2b\nup","Etv1 long\ndown","Brd4 long\ndown"))
np <- reticulate::import("numpy",convert = FALSE)
for (version in names(versions)) {
  sets <- read_table(paste0("published_gene_sets",versions[[version]],".tsv"))
  joined <- left_join(sets,effects,by = "gid",relationship = "many-to-many") %>%
    filter(baseline >= 10,chrom %in% paste0("chr",1:19),is.finite(bap1))
  observations <- kernels <- lines <- list()
  for (age in c("adult","p12")) for (i in seq_len(nrow(external))) {
    d <- filter(joined,stage == age,panel == external$panel[i],direction == external$side[i])
    x <- d$bap1
    bandwidth <- sd(x) * length(x)^(-1/5)
    grid <- seq(min(x),max(x),length.out = 100L)
    density <- vapply(grid,function(z) mean(dnorm(z,x,bandwidth)),numeric(1))
    width <- .39 * density / max(density)
    curve_id <- paste(age,i)
    kernels[[curve_id]] <- data.frame(stage = age,panel = external$panel[i],order = i,
      category = curve_id,position = c(i-width,i+rev(width)),value = c(grid,rev(grid)),bandwidth)
    lines[[curve_id]] <- data.frame(stage = age,order = i,median = median(x),n = length(x))
    stream <- np$random$default_rng(as.integer(4751+i-1L))
    d$position <- i + as.numeric(reticulate::py_to_r(stream$uniform(-.25,.25,as.integer(nrow(d)))))
    d$outside <- d$bap1 < -3.5 | d$bap1 > 2.2
    observations[[curve_id]] <- d
  }
  points <- bind_rows(observations)
  medians <- bind_rows(lines)
  densities <- bind_rows(kernels)
  counts <- points %>% group_by(stage) %>% summarise(omitted = sum(outside),.groups = "drop")
  write_plot(points,paste0("effects_",version))
  write_plot(medians,paste0("medians_",version))
  write_plot(densities,paste0("kernels_",version))
  make_panel <- function(age) {
    at_age <- filter(medians,stage == age)
    missing <- counts$omitted[counts$stage == age]
    ggplot(filter(points,stage == age),aes(position,bap1)) +
      geom_polygon(data = filter(densities,stage == age),aes(y = value,group = category,fill = panel),alpha = .55) +
      geom_hline(yintercept = 0,colour = "grey55",linetype = 2) +
      geom_point(alpha = .27,size = .65,colour = "grey18") +
      geom_segment(data = at_age,aes(x = order-.19,xend = order+.19,y = median,yend = median),linewidth = .65) +
      scale_fill_manual(values = c(etv1 = "#3D779D",brd4 = "#AC613A",top1_2b = "#5D8762",
                                   etv1_loss = "#3D779D",brd4_loss = "#AC613A"),guide = "none") +
      scale_x_continuous(breaks = 1:8,labels = paste0(external$label,"\n(n = ",at_age$n,")")) +
      coord_cartesian(ylim = c(-3.5,2.2),expand = FALSE,xlim = c(.42,8.58)) +
      labs(title = stage_labels[[age]],subtitle = paste(missing,"estimates outside the displayed range"),
           x = NULL,y = "Bap1 log2(mutant / control)") +
      theme_minimal(base_size = 11) + theme(panel.grid.major.x = element_blank())
  }
  distribution <- make_panel("adult") / make_panel("p12")
  ggsave(file.path(fig,paste0("14j_effects_",version,".pdf")),distribution,
         width = 11.2,height = 8.8,device = cairo_pdf)
}
