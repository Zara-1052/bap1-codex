# 31_panels/section_31l3_companion_figures.R
# How do compartment shifts differ from inclusion and loop changes?
# Unit  one plotted 25 kb bin, TAD or loop and one point per animal in 31l's PCA
# Inputs  31l2 display values and 31l scores
# Outputs  31_panels/figures/compartments_and_loops.pdf
# Working directory  research/R. Rscript 31_panels/section_31l3_companion_figures.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
setDTthreads(1L)
out <- "31_panels/tables/homer"
figure <- "31_panels/figures/compartments_and_loops.pdf"
d <- fread(file.path(out,"display_bins.tsv.gz"))
counts <- fread(file.path(out,"plotted_counts.tsv"))
domains <- fread(file.path(out,"display_domains.tsv"))
loops <- fread(file.path(out,"display_loops.tsv.gz"))
histogram <- fread(file.path(out,"earlier_histogram.tsv"))
pca <- fread("31_panels/tables/s1_pca.tsv")
variance <- fread(file.path(out,"display_variance.tsv"))
colours <- c(A="#c36a28",B="#23658b",NS="#acb7bf")
q_line <- -log10(.05)
lim <- c(-1.5,2.1)
pca[,condition:=ifelse(startsWith(sample,"WT"),"Control","Mutant")]

# 31l3.1  Compare all display bins with actual sign flips
# In the adult figure, points outside the printed limits still count
# toward the reported correlation and switch percentage.
pc1_scatter <- function(stage) {
    x <- d[age==stage]
    label <- counts[age==stage]
    limits <- if (stage=="adult") lim else range(c(x$pc1_ctrl,x$pc1_mut)) + c(-.04,.04)
    p <- ggplot(x,aes(pc1_ctrl,pc1_mut)) +
        geom_abline(intercept=0,slope=1,linetype="dashed",colour="grey50")+
        geom_point(size=.42,alpha=.13,colour="#415462",shape=16)+
        geom_point(data=x[flip==TRUE],colour="#a43b3b",alpha=.55,size=.57,shape=16)+
        geom_hline(yintercept=0,linewidth=.25)+geom_vline(xintercept=0,linewidth=.25)+
        coord_cartesian(xlim=limits,ylim=limits,expand=FALSE)+
        labs(title=paste(stage,"control and mutant PC1"),
             subtitle=sprintf("R² = %.2f.  Red indicates %.1f%% with a change in sign.",label$r_squared,label$switch_rate),
             x="Control PC1",y="Mutant PC1")+theme_classic(base_size=10)
    p
}
first <- pc1_scatter("P13")
volcano <- ggplot(d[order(toward!="NS")],aes(dPC1,neglog10q,colour=toward))+
    geom_point(alpha=.36,shape=16,size=.48)+
    geom_hline(yintercept=q_line,linetype="dotted")+geom_vline(xintercept=0,linewidth=.27)+
    scale_colour_manual(values=colours,labels=c("Toward A","Toward B","NS"))+
    guides(colour=guide_legend(override.aes=list(size=2.8,alpha=1)))+
    coord_cartesian(xlim=c(-1,1)*counts$x_limit[1],ylim=c(0,counts$y_limit[1]),expand=FALSE)+
    facet_wrap(vars(factor(age,levels=c("P13","adult"))),nrow=1)+
    labs(title="Significance depends on the six library scores",x="PC1 change (mutant − control)",y="−log₁₀ adjusted P",
         colour=NULL)+theme_bw(base_size=10)+theme(legend.position="bottom")
pc_page <- (first | pc1_scatter("adult")) / volcano +
        plot_annotation(title="A change in the compartment score need not switch its sign",
                 caption="The dashed diagonal indicates equal means. NS indicates adjusted P ≥ 0.05.")

# 31l3.2  Restore the two displayed contact populations and an earlier layout
volcano_group <- function(x,axis,title,xlab,limits=NULL,upper=NULL) {
    x[,effect:=get(axis)]
    p <- ggplot(x[order(state!="NS")],aes(effect,neglog10q,colour=state))+
        geom_point(size=.7,shape=16,alpha=.55)+
        geom_hline(yintercept=q_line,linetype=2)+geom_vline(xintercept=0,linewidth=.3)+
        scale_colour_manual(values=c(down="#23658b",up="#c36a28",NS="#9ba7b0"),
                          breaks=c("down","up","NS"),labels=c("Lower","Higher","NS"))+
        guides(colour=guide_legend(override.aes=list(size=2.8,alpha=1)))+
        labs(title=title,x=xlab,y="−log₁₀ adjusted P",colour=NULL)+
        theme_classic(base_size=10)+theme(legend.position="bottom")
    if (!is.null(limits)) p <- p+coord_cartesian(xlim=c(-limits,limits),ylim=c(-.3,upper),expand=FALSE)
    p
}
dom <- volcano_group(domains,"difference","Adult domains","Inclusion ratio change (mutant − control)")+
    geom_vline(xintercept=c(-.1,.1),linetype="dotted",linewidth=.3)
hist <- ggplot(histogram)+geom_rect(aes(xmin=left,xmax=right,ymin=0,ymax=n),fill="#527789")+
    geom_vline(xintercept=0,linetype=2)+theme_classic(base_size=10)+
    labs(title="P13 distribution in the earlier display",x="PC1 change (mutant − control)",y="Number of bins")
loop_plot <- function(id,title) {
    x <- loops[edition==id]
    volcano_group(x,"logFC",title,"Loop log₂ fold change (mutant / control)",x$x_limit[1],x$y_limit[1])
}
second <- (dom | hist) / (loop_plot("dec19","Earlier loop ranking") | loop_plot("later_lab","Later loop ranking"))+
    plot_annotation(title="Domain inclusion and contact change have different eligibility rules",
        caption="NS includes domains below the absolute 0.1 change cutoff or adjusted P threshold. Both loop panels use FDR < 0.05.")

# 31l3.3  Keep the observed PCA percentages to two decimal places
pca[,axis := variance[pca,on=.(tp=age),sprintf("%s   PC1 %.2f%%     PC2 %.2f%%",tp,PC1_var,PC2_var)]]
score <- ggplot(pca,aes(PC1,PC2,colour=condition,label=sample))+
    geom_hline(yintercept=0,colour="grey75")+geom_vline(xintercept=0,colour="grey75")+
    geom_point(size=2.5)+ggrepel::geom_text_repel(seed=42,size=3,show.legend=FALSE)+
    facet_wrap(~axis,scales="free")+scale_colour_manual(values=c("#23658b","#b65428"))+
    labs(title="PCA of six PC1 profiles per age",x="First component",y="Second component",colour=NULL)+
    theme_bw(base_size=11)+theme(legend.position="bottom")
grDevices::cairo_pdf(figure,width=10.5,height=7.9,onefile=TRUE)
print(pc_page)
print(second)
print(score)
invisible(dev.off())
cat("Saved all three pages in",figure,"\n")
