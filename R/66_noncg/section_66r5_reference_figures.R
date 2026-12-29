# 66_noncg/section_66r5_reference_figures.R
# Does conditioning on GST gain change the observed CH relationship?
# Unit  one GST interval, with the historical center width and CH measurements
# Inputs  66r1–4 signal, fits, strata and resampling results
# Outputs  figures/reference_CH.pdf and tables/legacy58/plot_{bands,signal,levels}.tsv.gz
# Working directory  research/R. Rscript 66_noncg/section_66r5_reference_figures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables/legacy58"
out <- "66_noncg/figures/reference_CH.pdf"
d <- readRDS(file.path(folder,"peak_signal.rds"))
strata <- readRDS(file.path(folder,"strata.rds"))
groups <- fread(file.path(folder,"peak_groups.tsv"))
counts <- fread(file.path(folder,"detection.tsv"))
comparisons <- fread(file.path(folder,"rank_tests.tsv"))
correlations <- fread(file.path(folder,"association.tsv"))
tests <- fread(file.path(folder,"trends.tsv"))
quartiles <- fread(file.path(folder,"quartiles.tsv"))
joint <- fread(file.path(folder,"joint.tsv"))
draw <- fread(file.path(folder,"residual_sample.tsv.gz"))
three <- fread(file.path(folder,"three_groups.tsv.gz"))
ink <- "#163342"
classes <- c("Non-CG Candidate" = "#805294","CG-Concordant" = "#bf4a3d")
conditions <- c("MeCP2 Up" = "#c56c25","MeCP2 Down" = "#6162a5","Not Significant" = "#8b9aaa")
style <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold",size = 12,color = ink),
    plot.subtitle = element_text(size = 10,color = "#455e6c"),legend.position = "bottom",
    legend.title = element_blank(),plot.margin = margin(12,12,8,10))
page <- theme(plot.title = element_text(face = "bold",size = 17,color = ink),
     plot.subtitle = element_text(size = 12,color = "#455e6c"),plot.caption = element_text(size = 10,hjust = 0),
     plot.margin = margin(14,16,12,16))

# 66r5.1  Recover the earlier groups and their paired scatter comparisons
# Each curve is fit once across the displayed peaks. The colors mark
# subgroup membership and never split a fitted trend.
gains <- d[mecp2_class == "MeCP2 Up" & is.finite(ecker_ch)]
gains[, peak_group := factor(peak_group,levels = names(classes))]
pooled <- d[mecp2_class != "Not Significant" & is.finite(residual) & is.finite(ecker_ch)]
up <- strata$sets[["MeCP2-Up (OLS)"]]
up[, quartile_label := factor(paste0("Q",quartile),levels = paste0("Q",1:4))]
observed <- rbindlist(list(pooled = pooled[,.(chr,start,end,mecp2_class,peak_group,ecker_ch,residual)],
        gains = up[,.(chr,start,end,mecp2_class,peak_group,ecker_ch,residual,quartile)]),idcol = "population",fill = TRUE)
write_precise(observed,file.path(folder,"plot_signal.tsv.gz"))
# The historical smoothers use 80 points and a pointwise 95% band.
trend <- function(x,local = FALSE) {
    grid <- data.frame(ecker_ch = seq(min(x$ecker_ch),max(x$ecker_ch),length.out = 80L))
    if (local) {
        model <- loess(residual ~ ecker_ch,data = x,span = .75)
        pred <- predict(model,newdata = grid,se = TRUE)
        half <- qt(.975,pred$df)*pred$se.fit
        return(data.table(grid,fit = pred$fit,lwr = pred$fit-half,upr = pred$fit+half))
    }
    model <- lm(residual ~ ecker_ch,data = x)
    data.table(grid,predict(model,newdata = grid,interval = "confidence"))
}
bands <- list(pooled = trend(pooled),gains = trend(up),loess = trend(up,TRUE))
write_precise(rbindlist(bands,idcol = "population"),file.path(folder,"plot_bands.tsv.gz"))
rho_text <- function(label) {
    row <- correlations[population == label]
    sprintf("Spearman ρ = %.4f,  p = %.2g,  n = %s",row$rho,row$p,format(row$n,big.mark = ","))
}
points <- function(x,band,field,colors,title,subtitle) {
    ggplot(x,aes(ecker_ch,residual)) +
        geom_hline(yintercept = 0,linetype = 2,color = "grey48",linewidth = .3) +
        geom_point(aes(color = .data[[field]]),alpha = .17,size = .65) +
        geom_ribbon(data = band,aes(x = ecker_ch,ymin = lwr,ymax = upr),inherit.aes = FALSE,
                    alpha = .25,fill = "#25343b") +
        geom_line(data = band,aes(y = fit),linewidth = .85,color = "#a53730") +
        scale_color_manual(values = colors) + guides(color = guide_legend(override.aes = list(alpha = 1,size = 2.3))) +
        labs(title = title,subtitle = subtitle,x = "Reference CH signal per base",y = "GST Fold residual") + style
}
compare <- function(data,field,title,subtitle) {
    ggplot(data,aes(peak_group,.data[[field]],fill = peak_group)) +
         geom_violin(scale = "width",alpha = .7,linewidth = .45) +
         geom_boxplot(width = .16,fill = "white",outlier.size = .25) +
         scale_fill_manual(values = classes,guide = "none") +
         labs(title = title,subtitle = subtitle,x = NULL,y = "Reference signal per base") + style
}
ch <- compare(gains,"ecker_ch","57a    Reference CH in GST gains",
             sprintf("Wilcoxon p = %.2g",comparisons[left == "Non-CG Candidate" & field == "ecker_ch",p]))
cg <- compare(gains,"ecker_cg","57d    CG control in the same gains",
             sprintf("Wilcoxon p = %.2g",comparisons[left == "Non-CG Candidate" & field == "ecker_cg",p]))
pool <- points(pooled,bands$pooled,"mecp2_class",conditions,"57b    Both GST directions",rho_text("all_significant"))
counts[,group := factor(group,levels = c(names(classes),"MeCP2 Down"))]
detected <- ggplot(counts,aes(group,pct,fill = group)) + geom_col(width = .6) +
     geom_text(aes(label = sprintf("%d / %d",detected,total)),vjust = -.6) +
     scale_fill_manual(values = c(classes,conditions["MeCP2 Down"]),guide = "none") +
     coord_cartesian(ylim = c(0,120)) +
     labs(title = "57c    Reference CH detection",subtitle = "Every tested peak here has positive signal. An odds ratio is undefined.",
          x = NULL,y = "Peaks with positive CH signal (%)") + style

# 66r5.2  The Ecker tracks and evoC have very different effective support
# For 57e the original display sampled 10,000 nonsignificant windows.
# The test still uses the full sets of gains and losses.
three[,mecp2_class := factor(mecp2_class,levels = names(conditions))]
direction <- ggplot(three,aes(mecp2_class,ecker_ch,fill = mecp2_class)) +
      geom_violin(scale = "width",alpha = .75) + geom_boxplot(width = .15,outlier.size = .25,fill = "white") +
      scale_fill_manual(values = conditions,guide = "none") +
      labs(title = "57e    Direction of GST change",subtitle = sprintf("10,000 nonsignificant sites sampled. Gain vs loss p = %.2g.",
        comparisons[left == "MeCP2 Up" & right == "MeCP2 Down",p]),x = NULL,y = "Reference CH signal per base") + style
levels <- melt(gains,id.vars = c("chr","start","end","peak_group"),
       measure.vars = c("ecker_ch","evoc_chg_mean","evoc_chh_mean"),variable.name = "field",value.name = "signal")
levels[, assay := factor(field,levels = c("ecker_ch","evoc_chg_mean","evoc_chh_mean"),
                   labels = c("Reference CH","evoC CHG","evoC CHH"))]
write_precise(levels,file.path(folder,"plot_levels.tsv.gz"))
coverage <- ggplot(levels,aes(peak_group,signal,fill = peak_group)) +
       geom_violin(scale = "width",linewidth = .35,alpha = .6) +
       geom_boxplot(width = .16,fill = "white",outlier.size = .55) + facet_wrap(~assay,scales = "free_y") +
       scale_fill_manual(values = classes) + scale_x_discrete(labels = c("Candidate","Concordant")) +
       labs(title = "57f    Coverage in the two assays",subtitle = "Each set uses the same GST gains. Most evoC CH values are zero.",
            x = NULL,y = "Signal per base") + style

# 66r5.3  Separate gains, repeat the local trend and retain the loss control
gain <- points(up,bands$gains,"peak_group",classes,"58a    Restrict to GST gains",rho_text("gain"))
local <- points(up,bands$loess,"quartile_label",c(Q1="#adbed7",Q2="#7487b7",Q3="#7054a0",Q4="#472979"),
            "58d    Shape within gains","Local regression with a 95% band, grouped by CH quartile")
show_medians <- function(label,title) {
    rows <- quartiles[group == label]
    pvalues <- tests[group == label]
    subtitle <- sprintf("Increasing trend p = %.3g. Kruskal–Wallis p = %.2g.",
             pvalues$p_value[1L],pvalues$p_value[3L])
    ggplot(rows,aes(factor(quartile),median_residual,fill = quartile)) +
        geom_col(width = .6) + geom_errorbar(aes(ymin = ci_lo,ymax = ci_hi),width = .18) +
        geom_hline(yintercept = 0,linetype = 2,linewidth = .4) +
        scale_fill_gradient(low = "#cbcde6",high = "#623c8d",guide = "none") +
        scale_x_discrete(labels = paste0("Q",rows$quartile,"\nn = ",rows$n)) +
        labs(title = title,subtitle = subtitle,x = "Reference CH quartile",y = "Median GST residual") + style
}
high <- show_medians("MeCP2-Up (OLS)","58b    GST gains")
low <- show_medians("MeCP2-Down (OLS)","58c    GST losses")
joint[,cg_group := factor(cg_group,levels = c("CG Low","CG High"))]
joint[,ch_group := factor(ch_group,levels = c("CH Low","CH High"))]
heat <- ggplot(joint,aes(ch_group,cg_group,fill = median_residual)) +
     geom_tile(color = "white",linewidth = 1) +
     geom_text(aes(label = sprintf("%.3f\nn = %d",median_residual,n)),color = ink,size = 4) +
     scale_fill_gradient(low = "#e1e9f0",high = "#efad7c") +
     labs(title = "58e    GST gains by CG and CH",subtitle = "Median residual by reference median split",x = NULL,y = NULL) + style
fit <- fread(file.path(folder,"regression.tsv"))
scatter <- ggplot(draw,aes(ols_residual,qr_residual)) +
       geom_point(alpha = .08,size = .45,color = ink) + geom_abline(color = "#a53730",linetype = 2) +
       labs(title = "58f    Alternative regression",subtitle = sprintf("All-peak ρ = %.4f. Display sample n = %s.",
                     fit$residual_cor_spearman[1],format(nrow(draw),big.mark = ",")),
            x = "OLS residual",y = "Median-regression residual") + style

# 66r5.4  Keep the two historical three-panel groupings on the final page
cairo_pdf(out,width = 14,height = 9,onefile = TRUE)
print(((ch | pool) / (detected | cg)) + plot_annotation(title = "Which GST gains have high reference CH?",
       subtitle = "Each signal is averaged over the entire interval. The candidate group lacks an increase in local 5mCG.",
       caption = "The reference assay is wild-type cerebellum. The GST contrast is mutant minus control.",theme = page))
print((direction / coverage) + plot_annotation(title = "Detection differs across the reference and laboratory assays",
       subtitle = "Wild-type cerebellum WGBS and merged evoC signals at the same GST intervals",theme = page))
print(((gain | local) / (high | low)) + plot_annotation(title = "The gain-only association remains negative",
       subtitle = "Stratifying by GST direction attenuates the pooled relationship. Both reference CH and CG differ by peak group.",
       caption = "Median intervals resample peaks 1,000 times within each quartile. Nearby peaks share genomic context.",theme = page))
print((heat | scatter) + plot_annotation(title = "Reference methylation and the regression choice",
       subtitle = "Joint reference classes use GST gains. The regression comparison includes both directions and nonsignificant peaks.",theme = page))
print(((ch | pool | cg) / (gain | high | heat)) +
       plot_annotation(title = "Earlier reference panels 57g and 58g",
         subtitle = "The pooled and gain-only comparisons use different sets of GST peaks.",theme = page))
invisible(dev.off())
cat("Saved the complete CH comparisons to",out,"\n")
