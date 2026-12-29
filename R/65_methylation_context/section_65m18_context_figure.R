# 65_methylation_context/section_65m18_context_figure.R
# How do pooled call fractions, coverage matching and the apparent sex axis fit together?
# Unit    A context, a decile with at least 100 rows, an adult pool or one of 35 splits.
# Inputs  65m08, 65m09, 65m12 and 65m14 summaries.
# Outputs 65_methylation_context/figures/result4_audit.{pdf,png}, panel_c_models.pdf,
#         tables/plot_*.tsv and historical/result4_original_label.pdf.
# From research/R in cleave run   Rscript 65_methylation_context/section_65m18_context_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("65_methylation_context/information.R")
figures <- Sys.getenv("METH4_FIGURES","65_methylation_context/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
dir.create(historical,recursive=TRUE,showWarnings=FALSE)
summary <- read.delim(file.path(tables,"context_summary.tsv"))
strata <- read.delim(file.path(tables,"stratified_by_information.tsv"))
components <- read.delim(file.path(tables,"pca_columns.tsv"))
splits <- read.delim(file.path(tables,"relabeling_35.tsv"))
labels <- setNames(c("Genes","Shores","Shelves","Promoters","Islands","TSS"),contexts)
palette <- c("#2473A8","#CF562A","#0A896D","#7051A0")
models <- c("Lab binomial","edgeR QL","limma asin")
panel_theme <- theme_minimal(base_size=10.5)+theme(
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  plot.title=element_text(face="bold",size=11),axis.title=element_text(size=9),
  axis.text=element_text(colour="#273747"),legend.title=element_blank(),
  legend.text=element_text(size=8),legend.position="bottom",legend.key.width=grid::unit(.9,"lines"))

# 1. Recover the six-digit summaries read by the original plot.
# The 5mCG and 5hmCG bars use one common order of annotation contexts.
bars <- list()
for (mark in marks) for (method in c("lab","edgeR","asin")) {
  k <- match(method,c("lab","edgeR","asin"))
  x <- match(summary$context,contexts)-1L+(k-2)*.26
  values <- summary[[paste0(method,"_",mark,"_pct_auto")]]
  bars[[paste(mark,method)]] <- data.frame(context=summary$context,mark,model=models[k],
    tested=summary$tested_auto,percent=significant_digits(values,6L),x,width=.24)
}
bars <- bind_rows(bars)
bar_plot <- function(chem,title) {
  data <- bars[bars$mark==chem,]
  data$model <- factor(data$model,levels=models)
  names <- paste0(labels,"\n",format(summary$tested_auto,big.mark=",",trim=TRUE))
  ggplot(data,aes(x,percent,fill=model))+geom_col(width=.24)+
    scale_fill_manual(values=palette[1:3])+scale_x_continuous(breaks=0:5,labels=names)+
    scale_y_continuous(limits=c(0,60),expand=expansion(mult=c(0,.02)))+
    labs(x=NULL,y="Autosomal rows called at q < 0.05 (%)",title=title)+panel_theme+
    theme(axis.text.x=element_text(size=8,angle=30,hjust=1))
}
a <- bar_plot("mc","A   5mCG calls")
b <- bar_plot("hmc","B   5hmCG calls")
write_precise(bars,file.path(tables,"plot_calls.tsv"))

# 2. The source draws pool_pct, the limma asin rate, under an edgeR
# axis label. Restore the intended meaning of the displayed series.
# Show the actual edgeR calculation independently on the same rows.
lines <- strata %>% filter(mark=="mc",context %in% contexts[1:4],n>=100) %>%
  mutate(x=significant_digits(logN_median,6L),angular=significant_digits(pool_pct,6L),
         paired=significant_digits(edgeR_pct,6L),difference=paired-angular) %>%
  arrange(match(context,contexts),decile)
print(lines %>% filter(abs(difference)==max(abs(difference))))
line_plot <- function(field,axis) {
  ggplot(lines,aes(x,.data[[field]],colour=context,group=context))+
    geom_line(linewidth=.8)+geom_point(size=1.8)+
    scale_colour_manual(values=setNames(palette,contexts[1:4]),labels=labels[contexts[1:4]],breaks=contexts[1:4])+
    scale_x_continuous(limits=c(2.3,5))+scale_y_continuous(limits=c(0,60))+
    labs(x="Median log10 classified calls in decile",y=axis,title="C   5mCG by information")+
    panel_theme+theme(legend.spacing.x=grid::unit(1,"pt"))
}
corrected <- line_plot("angular","Called by limma asin (%)")
older <- line_plot("angular","Called by edgeR QL (%)")
paired <- line_plot("paired","Called by edgeR QL (%)")+labs(title="Same deciles under edgeR QL")
write_precise(lines,file.path(tables,"plot_information.tsv"))

# 3. The plotted assay scores had already been printed to one decimal.
# Sign conventions for the two comparison axes are stated in 65m14.
scores <- components %>% filter(mark=="mc") %>%
  mutate(id=sub("evoC-Bap1-","",sample_id,fixed=TRUE),
         x=as.numeric(sprintf("%.1f",PC1)),y=as.numeric(sprintf("%.1f",PC2)))
pca_panel <- function(label,title) {
  d <- scores[scores$subset==label,]
  ggplot(d,aes(x,y,colour=sex,shape=condition,label=id))+
    geom_hline(yintercept=0,colour="grey80")+geom_vline(xintercept=0,colour="grey80")+
    geom_point(size=2.9)+ggrepel::geom_text_repel(size=2.65,seed=85,colour="#283949",
         max.overlaps=Inf,show.legend=FALSE)+
    scale_x_continuous(expand=expansion(mult=.18))+scale_y_continuous(expand=expansion(mult=.15))+
    scale_shape_manual(values=c(control=16,mutant=17))+
    scale_colour_manual(values=c(female=palette[2],male=palette[1]))+
    labs(x=sprintf("PC1 (%.1f%%), r with genotype %.2f",d$PC1_variance[1],d$r_genotype[1]),
         y=sprintf("PC2 (%.1f%%), r with sex %.2f",d$PC2_variance[1],d$r_sex[1]),title=title)+panel_theme
}
d <- pca_panel("all (lab section 85)","D   Gene 5mCG, all chromosomes")
e <- pca_panel("autosomes","E   Gene 5mCG, autosomes")
write_precise(scores,file.path(tables,"plot_pca.tsv"))

# 4. Normalize to the median squared contrast over all 35 labelings.
# The small horizontal offsets separate points at similar values.
dots <- splits %>% filter(context=="genes",mark=="mc",!pool_offset_removed) %>%
  mutate(value=significant_digits(ms_pp2,6L)) %>% group_by(cls) %>%
  arrange(value,.by_group=TRUE) %>% mutate(relative=value/median(value),
    x=ifelse(cls=="auto",0,1.6)+.12*sin((row_number()-1L)*2.1)) %>% ungroup()
tag <- dots %>% filter(label %in% c("G","S","B")) %>%
  mutate(text=paste0(recode(label,G="genotype",S="sex",B="batch"),"  ",rank_ms,"/35"))
f <- ggplot(dots,aes(x,relative))+
  geom_point(aes(colour=cls),alpha=.7,size=1.9,show.legend=FALSE)+
  geom_point(data=tag,shape=1,size=3.6)+
  ggrepel::geom_text_repel(data=tag,aes(label=text),seed=35,size=2.8,nudge_x=.4,
                           min.segment.length=0,max.overlaps=Inf,box.padding=.3)+
  scale_colour_manual(values=c(auto=palette[1],X=palette[2]))+
  scale_y_log10()+scale_x_continuous(limits=c(-.4,3),breaks=c(0,1.6),
      labels=c("Autosomes\n20,109 genes","Chromosome X\n869 genes"))+
  labs(title="F   Gene 5mCG, balanced splits",x=NULL,y="Mean square / median of splits (log scale)")+
  panel_theme
write_precise(dots,file.path(tables,"plot_splits.tsv"))
write_precise(tag,file.path(tables,"plot_split_labels.tsv"))

# 5. Preserve both captions. Only the method label in C changes.
assemble <- function(panel,title) {
  wrap_plots(a,b,panel,d,e,f,ncol=3)+plot_annotation(title=title,
     caption="Panel C includes context-decile groups with at least 100 rows. The same eight pools supply all 35 splits.",
     theme=theme(plot.title=element_text(face="bold",size=15),plot.caption=element_text(size=9)))
}
plot <- assemble(corrected,"Adult methylation across genomic contexts")
original <- assemble(older,"Historical label error in C     The plotted series uses limma asin")
ggsave(file.path(figures,"result4_audit.pdf"),plot,width=14.5,height=8.7,device=cairo_pdf)
ggsave(file.path(figures,"result4_audit.png"),plot,width=14.5,height=8.7,dpi=200)
ggsave(file.path(figures,"panel_c_models.pdf"),corrected+paired,width=10,height=4.3,device=cairo_pdf)
ggsave(file.path(historical,"result4_original_label.pdf"),original,width=14.5,height=8.7,device=cairo_pdf)
cat("Saved both method labels, actual methods and plot tables in",figures,historical,tables,"\n")
