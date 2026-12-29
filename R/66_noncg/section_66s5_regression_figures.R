# 66_noncg/section_66s5_regression_figures.R
# Which signals distinguish steady GST abundance from GST change?
# Unit  a peak-level regression, coefficient, penalty or one measured interval
# Inputs  66s2–4 model and state tables
# Outputs  66_noncg/figures/merged_regressions.pdf and
#          66_noncg/tables/legacy62/plot_{models,states,residuals}.tsv or .tsv.gz
# Working directory  research/R. Rscript 66_noncg/section_66s5_regression_figures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables/legacy62"
out <- "66_noncg/figures/merged_regressions.pdf"
read <- function(file) fread(file.path(folder,paste0(file,".tsv")))
models <- read("models")
states <- read("states")[coordinates == "laboratory"]
partition <- read("partition")[version == "laboratory"]
path <- read("lasso_path")[kind == "binding"]
penalties <- read("lasso_lambdas")[kind == "binding"]
coefficients <- read("standardized")[analysis == "binding"]
curves <- read("residual_band")
effect <- read("residual_chromatin")[mark == "k27me3_log2fc"]
fit <- read("residual_model")
ink <- "#163342"
labels <- c(cg_mc_ctrl_log = "5mCG",cg_hmc_ctrl_log = "5hmCG",k27me3_ctrl_log = "H3K27me3",
         k27ac_ctrl_log = "H3K27ac",k119ub_ctrl_log = "H2AK119ub",atac_ctrl_log = "ATAC",
         k4me3_ctrl_log = "H3K4me3",k36me3_ctrl_log = "H3K36me3",k27me1_ctrl_log = "H3K27me1")
style <- theme_minimal(base_size = 11.5) +
    theme(panel.grid.minor = element_blank(),plot.title = element_text(size = 13,color = ink,face = "bold"),
          plot.subtitle = element_text(color = "#455e6c",size = 10),legend.position = "bottom",
          legend.title = element_blank(),plot.margin = margin(10,12,8,10))
page <- theme(plot.title = element_text(face = "bold",size = 18,color = ink),
     plot.subtitle = element_text(size = 12,color = "#455e6c"),plot.caption = element_text(size = 10,hjust = 0),
     plot.margin = margin(12,14,12,14))

# 66s5.1  Show the historical predictor sets and their original partition
# The differential CG-only set has one predictor. Its full model includes
# both marks. Correctly matched partitions are retained separately in 66s2.
models[, type := factor(type,levels = c("Binding level","Differential"))]
models[, group := factor(model,levels = c("CG only","Chromatin only","Full (CG + Chromatin)"),
                          labels = c("CG","Chromatin","Full"))]
write_precise(models,file.path(folder,"plot_models.tsv"))
a <- ggplot(models,aes(type,r_squared,fill = group)) + geom_col(position = position_dodge(.82),width = .75) +
    geom_text(aes(label = sprintf("%.4f",r_squared)),position = position_dodge(.82),vjust = -.45,size = 3) +
    scale_fill_manual(values = c("#bd5047","#347995","#774c91")) +
    scale_y_continuous(expand = expansion(mult = c(0,.15))) +
    labs(title = "62a    Variation explained at tested GST peaks",subtitle = "All six models use the same 202,574 intervals.",
       x = NULL,y = "In-sample R²") + style
partition[, component := factor(component,levels = c("Unexplained","Chromatin unique","Shared","CG unique"))]
b <- ggplot(partition,aes(fraction,type,fill = component)) +
    geom_col(width = .55) +
    geom_text(aes(label = ifelse(fraction > .02,sprintf("%.1f%%",100*fraction),"")),
             position = position_stack(vjust = .5),size = 3.3,color = ink) +
    scale_fill_manual(values = c("#e2e6e9","#72abc4","#eece9a","#c6574e")) +
    scale_x_continuous(labels = scales::label_percent()) +
    labs(title = "62b    Historical partition",subtitle = "Differential chromatin share also contains omitted 5hmCG.",
         x = "Fraction of GST variance",y = NULL) + style

# 66s5.2  Trace each coefficient through the penalty path
# Show the two selected penalties for the binding-level model. The
# forest plot uses ordinary regression on standardized predictors.
path[, mark := labels[predictor]]
c <- ggplot(path,aes(log_lambda,coefficient,color = mark)) + geom_line(linewidth = .8) +
    geom_vline(xintercept = log(penalties$lambda_1se),linetype = 2,color = ink) +
    geom_vline(xintercept = log(penalties$lambda_min),linetype = 3,color = ink) +
    guides(color = guide_legend(nrow = 2)) +
    labs(title = "62c    LASSO estimates for binding level",subtitle = "Dashed line marks one SE. Dotted line marks minimum prediction error.",
       x = "Natural log of penalty",y = "Coefficient") + style
coefficients[, mark := factor(labels[predictor],levels = labels[predictor])]
d <- ggplot(coefficients,aes(estimate,mark,color = mark_type)) +
    geom_vline(xintercept = 0,linetype = 2,linewidth = .45) +
    geom_segment(aes(x = ci_lo,xend = ci_hi,yend = mark),linewidth = .9) + geom_point(size = 2.6) +
    scale_color_manual(values = c(Chromatin = "#347995",Methylation = "#bd5047")) +
    labs(title = "62d    Standardized control predictors",subtitle = "Conditional coefficient and 95% t interval",
        x = "Control GST log₂ signal per predictor SD",y = NULL) + style

# 66s5.3  Keep each state sample size and every measured residual point
state_plot <- melt(states,id.vars = c("chromatin_state","n"),measure.vars = c("r2_cg_only","r2_full"),
                   variable.name = "model",value.name = "r2")
state_plot[, label := paste0(gsub("_"," ",chromatin_state),"  (",format(n,big.mark = ",",trim = TRUE),")")]
write_precise(state_plot,file.path(folder,"plot_states.tsv"))
e <- ggplot(state_plot,aes(r2,reorder(label,r2),fill = model)) + geom_col(position = "dodge") +
  scale_fill_manual(values = c("#bd5047","#347995"),labels = c("5mCG only","Full")) +
  labs(title = "62e    Fit by chromatin class",subtitle = "One model per class. Sample sizes count GST peaks.",
       x = "GST change R²",y = NULL) + style
measured <- readRDS(file.path(folder,"model_inputs.rds"))
residuals <- measured[change_valid == TRUE,.(Chr,Start,End,k27me3_log2fc,residual = as.numeric(sprintf("%.15g",residual)))]
write_precise(residuals,file.path(folder,"plot_residuals.tsv.gz"))
f <- ggplot(residuals,aes(k27me3_log2fc,residual)) + geom_point(size = .28,color = "#4a6674",alpha = .13) +
      geom_vline(xintercept = 0,linetype = 2) + geom_hline(yintercept = 0,linetype = 2) +
      geom_ribbon(data = curves,aes(x = k27me3_log2fc,ymin = lwr,ymax = upr),inherit.aes = FALSE,
                      fill = "#bc5343",alpha = .35) +
      geom_line(data = curves,aes(y = fit),color = "#bc5343",linewidth = .85) +
      labs(title = "62f    H3K27me3 and GST residuals",
           subtitle = sprintf("Spearman ρ = %.4f. All seven signals together give R² = %.4f.",effect$rho,fit$r_squared),
           x = "H3K27me3 log₂(mutant / control)",y = "GST Fold residual after 5mCG adjustment") + style
cairo_pdf(out,width = 14,height = 9,onefile = TRUE)
print(((a | b) / (d | f)) + plot_annotation(title = "Merged chromatin signals and GST at the original test peaks",
       subtitle = "Laboratory comparison 62g. Measurements are conditional associations at selected intervals.",
       caption = "Binding level uses both CG marks. The differential baseline includes 5mCG alone. See 66s2 for the two consistent model sets.",theme = page))
print((c | e) + plot_annotation(title = "Which predictors and genomic classes distinguish the fits?",
       subtitle = "Cross-validation randomly assigns peaks. The independent chromosome split is in 66q7.",theme = page))
invisible(dev.off())
cat("Saved the merged regression figure in",out,"\n")
