# 39_trans/section_39u2_pc1_figures.R
# Does the association of contact change with PC1 depend on the age or edge set?
# Unit  a finite difference pair and the reference PC1 used for color
# Inputs  39r3 selected pairs, library contrasts and rank correlations
# Outputs  39_trans/figures/contacts_{q_file,installed,single,actual_grid}.pdf,
#          39_trans/tables/pc1_plot_labels.tsv
# Working directory  research/R. Rscript 39_trans/section_39u2_pc1_figures.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
source("shared/precision.R")
out <- "39_trans/tables"
figure <- "39_trans/figures"
versions <- c(q_file="Earlier inverse weights",installed="Released depth match",
                single="Single addition to the test count",actual_grid="Enumerated cis pairs")
values <- fread(file.path(out,"pc1_plot.tsv.gz"))
summary <- fread(file.path(out,"contact_summary.tsv"))
titles <- c(dev="Control development",P13="P13 genotype",adult="Adult genotype")

# 39u2.1  Read the three age and genotype comparisons on their own scales -
# Color is adult control PC1 for development and the corresponding
# control PC1 for each mutant comparison. Clip at the larger absolute
# second or 98th percentile, with a symmetric range around zero.
stats <- summary[mask=="excluded" & policy%in%names(versions) & endsWith(test,"_union")]
stats[, title := unname(titles[tp])]
stats[, comparison := ifelse(tp=="dev","adult / P13","mutant / control")]
stats[, annotation := sprintf("n = %s     ρ = %+.2f\nMedian log₂ ratio %+.2f",
                        format(n_finite,big.mark=",",trim=TRUE),rho_dOE_dPC1,median_dOE)]
write_precise(stats,file.path(out,"pc1_plot_labels.tsv"))
print(stats[,.(policy,tp,n_finite,rho_dOE_dPC1,median_dOE)])

# 39u2.2  Preserve each paired observation, including ties ----------------
panel <- function(version,period) {
    d <- values[policy==version & tp==period]
    row <- stats[policy==version & tp==period]
    stopifnot(nrow(row)==1L,nrow(d)==row$n_finite,all(d$limit==row$color_limit))
    ggplot(d,aes(dPC1,dOE,fill=colPC1)) +
        geom_hline(yintercept=0,col="grey65",linetype=2,linewidth=.28) +
        geom_vline(xintercept=0,col="grey65",linetype=2,linewidth=.28) +
        geom_point(shape=21,color=ink,stroke=.14,size=1.6,alpha=.75) +
        scale_fill_distiller(palette="RdBu",limits=c(-row$color_limit,row$color_limit),oob=scales::squish) +
        labs(title=row$title,subtitle=row$annotation,x="Change in mean endpoint PC1",
             y=paste0("Contact O/E   log₂(",row$comparison,")"),
             fill=if (period=="P13") "P13 control PC1" else "Adult control PC1") +
        axis_theme + theme(legend.title=element_text(size=8),legend.text=element_text(size=8),
                           legend.position="bottom",legend.key.width=grid::unit(.65,"cm"))
}
for (version in names(versions)) {
    p <- panel(version,"dev") + panel(version,"P13") + panel(version,"adult") +
         plot_layout(nrow=1L) + plot_annotation(title=versions[[version]],
         caption="Each point is one selected trans pair. Positive PC1 change points toward A. Contact estimates use the full-depth 3 × 3 window.")
    path <- file.path(figure,paste0("contacts_",version,".pdf"))
    ggsave(path,p,width=13.9,height=5.3,device=grDevices::cairo_pdf)
    cat("Saved",path,"\n")
}
