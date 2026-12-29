# 97_conference/section_97cf08_gene_panels.R
# Which claims on conference pages 7–9 depend on the selected population?
# Unit: one gene and one measured quantity or a two-way frequency table.
# Inputs: 97cf01, 03, 04 and 05. Outputs: figures/gene_effects.png,
# historical/state_bars.pdf, figures/chromatin.pdf, figures/relationships.png,
# corrected and historical heatmap labels and all transformed plot data.
# Working directory: research/R
# Rscript 97_conference/section_97cf08_gene_panels.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(patchwork)
})
source("shared/precision.R")
tables <- "97_conference/tables"
fig <- "97_conference/figures"
prior <- "97_conference/historical"
dir.create(fig,showWarnings=FALSE)
dir.create(prior,showWarnings=FALSE)
get_table <- function(file) data.table::fread(file.path(tables,file),data.table=FALSE,na.strings="NA")
base <- theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),
    plot.title=element_text(face="bold",size=11),legend.position="bottom")
cold <- "#206A86"
warm <- "#B44134"

# 1. Use the historical symbol-based calls in the first three panels.
# Below-threshold points are retained in the histogram and volcano.
classifications <- get_table("classifications.tsv.gz")
both <- filter(get_table("paired.tsv.gz"),both)
quadrants <- get_table("quadrant_counts.tsv")
colors <- c(below="grey82",higher=warm,lower=cold)
volcano <- ggplot(arrange(classifications,pass),aes(difference,height,colour=direction)) +
    geom_point(alpha=.55,size=.32) + geom_hline(yintercept=-log10(.05),linetype=2) +
    facet_wrap(~mark,scales="free_x") + scale_colour_manual(values=colors,name="Adult estimate") +
    labs(x="Mutant minus control (fraction)",y="−log₁₀ q",title="Minimum-q call per symbol") + base
joint <- ggplot(both,aes(difference_M,difference_H)) +
    geom_vline(xintercept=0,colour="grey50") + geom_hline(yintercept=0,colour="grey50") +
    geom_point(aes(colour=quadrant),size=.55,alpha=.42) +
    scale_colour_manual(values=c(Q1="grey55",Q2=cold,Q3="grey55",Q4=warm),guide="none") +
    geom_text(data=quadrants, aes(x,y,label=sprintf("%s   %s",quadrant,format(n,big.mark=","))),
              fontface="bold",size=3.2,colour="#142E46") + base +
    labs(x="5mCG difference (fraction)",y="5hmCG difference (fraction)",title="Significant for both forms")
hist <- ggplot(classifications,aes(points,fill=pass)) + geom_histogram(bins=50) +
    facet_wrap(~mark,scales="free_x") + scale_fill_manual(values=c("grey80",cold),name="q < 0.05") +
    labs(x="Mutant minus control (points)",y="Gene symbols",title="Distribution of effects") + base
density <- ggplot(filter(classifications,pass),aes(mark,points)) +
    geom_violin(fill="#9EC9CE",quantiles=c(.25,.5,.75),quantile.linetype=1) + base +
    geom_hline(yintercept=0,linetype=2) +
    labs(x=NULL,y="Mutant minus control (points)",title="Significant effects only")
panel <- ((volcano | joint) / (hist | density)) +
    plot_annotation(title="The predominant joint response combines more 5mCG with less 5hmCG",
    caption="Adult gene-body calls. Each mark selects its own minimum-q interval. The axes above show fractions.")
ggsave(file.path(fig,"gene_effects.png"),panel,width=11,height=8.8,dpi=180)

# 2. In the historical state bars the 5hmCG side inherited the 5mCG
# eligibility. A separate rendering shows all significant 5hmCG rows.
state <- get_table("state_totals.tsv")
state$state <- factor(state$state,levels=rev(c("Active_Promoter","Repressed_Promoter","Bivalent_Promoter",
       "Polycomb","Active_Enhancer","Poised_Enhancer","Unmarked")))
state$label <- paste(state$definition)
state_plot <- function(x) {
    ggplot(x,aes(pct,state)) + geom_col(fill=cold,width=.66) +
        geom_text(aes(label=sprintf("%.1f%%",pct)),hjust=-.12,size=3) +
        scale_x_continuous(limits=c(0,122),breaks=c(0,50,100)) + facet_wrap(~label,nrow=1) + base +
        labs(x="Percentage higher among called genes",y=NULL)
}
early <- state_plot(filter(state,definition!="5hmCG own list")) +
    labs(title="Historical selections",subtitle="5hmCG requires a significant call for both modifications.")
ggsave(file.path(prior,"state_bars.pdf"),early,width=9,height=4,device=cairo_pdf)

# 3. These two odds ratios use different populations. Keep all four
# reference categories for the compartment panel and omit the intercept
# for the logistic model. Intervals are on the original odds scale.
comp <- get_table("compartment_tests.tsv") %>%
    transmute(term=gsub(" -> "," in ",sub(" enriched","",test),fixed=TRUE),
              odds=odds_ratio,lo=ci_lower,hi=ci_upper,model="Compartment membership")
effects <- get_table("coefficients.tsv") %>%
    filter(version=="as_printed",term!="(Intercept)") %>%
    transmute(term=recode(term,atac_fold="ATAC",k27ac_fold="H3K27ac",k27me3_fold="H3K27me3",
               k119ub_fold="H2AK119ub"),odds=or,lo=or_lower,hi=or_upper,model="Adjusted 5mCG increase")
tests <- bind_rows(comp,effects)
write_precise(tests,file.path(fig,"forest.tsv"))
ratios <- ggplot(tests,aes(odds,reorder(term,odds))) + geom_vline(xintercept=1,linetype=2) +
    geom_pointrange(aes(xmin=lo,xmax=hi),colour=cold) + scale_x_log10(breaks=c(.2,.5,1,2,5,10)) +
    facet_wrap(~model,scales="free_y") + base +
    labs(x="Odds ratio (log scale), 95% interval",y=NULL)
contrast <- (state_plot(state) / ratios) + plot_layout(heights=c(1.1,1)) +
    plot_annotation(title="Changing the reference population changes the question",
      caption="The regression estimates a change per unit of log₂ Fold among 1,217 genes with all four marks.")
ggsave(file.path(fig,"chromatin.pdf"),contrast,width=11.5,height=7.4,device=cairo_pdf)

# 4. The RNA trend is a fitted line. Spearman rho refers to ranks.
# Each heatmap cell reports a relative frequency. Its odds ratio
# belongs to the entire 2 × 2 table, not to a cell.
rna <- get_table("scatter.tsv.gz")
trend <- get_table("expression_trend.tsv")
stat <- get_table("scatter_summary.tsv")
scatter <- ggplot(rna,aes(combined_pct,log2FC)) +
    geom_hline(yintercept=0,colour="grey60") +
    geom_point(aes(colour=status),alpha=.58,size=.64) +
    scale_colour_manual(values=c("RNA up"=warm,"RNA down"=cold,"small effect"="#DC922F",below="grey75"),name=NULL) +
    geom_ribbon(data=trend,aes(x=combined_pct,ymin=lwr,ymax=upr),inherit.aes=FALSE,alpha=.16) +
    geom_line(data=trend,aes(combined_pct,fit)) + base +
    labs(title=sprintf("RNA in %s genes with opposing calls    ·    Spearman ρ = %.3f",format(stat$n,big.mark=","),stat$rho),
         x="Absolute 5mCG and 5hmCG changes added (points)",y="Nuclear RNA log₂ change")
cells <- get_table("heatmap_cells.tsv") %>% filter(analysis %in% c("RNA","ATAC v321 as_printed")) %>%
    left_join(select(get_table("heatmap_tests.tsv"),analysis,odds),by="analysis",relationship="many-to-one") %>%
    mutate(M=factor(M,levels=c("up","down")),other=factor(other,levels=c("up","down")),
           label=sprintf("%s   ·   Fisher OR %.3f",if_else(analysis=="RNA","RNA","ATAC"),odds),
           text=sprintf("Observed %s\nExpected %.1f\n%s",format(observed,big.mark=",",trim=TRUE),expected,corrected_label))
write_precise(cells,file.path(fig,"enrichment.tsv"))
maps <- ggplot(cells,aes(other,M,fill=observed_over_expected)) + geom_tile(colour="white",linewidth=1.5) +
    geom_text(aes(label=text),size=3.6) +
    scale_fill_gradient2(low="#A6CDDE",mid="white",high="#EA997E",midpoint=1,guide="none") +
    facet_wrap(~label) + base + labs(x="RNA or net ATAC direction",y="5mCG direction",
                                    title="Observed counts relative to independence")
both_panels <- (scatter / maps) + plot_layout(heights=c(1.3,1)) +
    plot_annotation(caption="The RNA table includes all joint RNA and 5mCG calls. The accessibility table requires a nonzero net peak count.")
ggsave(file.path(fig,"relationships.png"),both_panels,width=10,height=8.5,dpi=180)
cat("Saved four adult figures in",fig,"and",prior,"\n")
