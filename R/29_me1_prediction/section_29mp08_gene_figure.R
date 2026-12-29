# 29_me1_prediction/section_29mp08_gene_figure.R
# Is H3K27me1 more informative about adult H3K27me3 between long genes than within them?
# Unit    a coding gene, H3K27me1 decile, genotype call or held prediction score
# Inputs  29mp07 saved scatter, quarter and prediction tables
# Outputs 29_me1_prediction/figures/ methyl_genes.pdf, methyl_genes.png and a historical labeling variant
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp08_gene_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
inputs <- "29_me1_prediction/tables"
out <- "29_me1_prediction/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- fread(file.path(inputs,"scatter_points.tsv.gz"))
notes <- fread(file.path(inputs,"scatter_statistics.tsv"))
deciles <- fread(file.path(inputs,"methyl_plot_deciles.tsv"))
quarters <- fread(file.path(inputs,"methyl_plot_quarters.tsv"))
prediction <- fread(file.path(inputs,"methyl_plot_prediction.tsv"))
ink <- "#132635"
blue <- "#146080"
gold <- "#CE660E"
purple <- "#8B345E"
quiet <- "#455868"
style <- theme_minimal(base_size=11,base_family="DejaVu Sans")+
  theme(text=element_text(colour=ink),plot.title.position="plot",plot.title=element_text(face="bold",size=13),
        plot.subtitle=element_text(size=10.5,colour=quiet,margin=margin(b=10)),
        axis.title=element_text(size=10.5),axis.text=element_text(colour=ink),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#DFE8EF",linewidth=.3),
        plot.margin=margin(11,14,10,14),legend.position="bottom",legend.title=element_blank(),
        legend.margin=margin(0,0,0,0))

# 29mp08.1  Show the same axes in both gene populations ----
scatter <- function(label,title,subtitle,previous) {
  x <- genes[group==label]
  curve <- deciles[group==label]
  stat <- notes[group==label]
  complete <- label=="all"
  stopifnot(nrow(x)==stat$n,all(abs(x$me1)<=3.1),all(x$adult>= -3.5 & x$adult<=5.4))
  text <- sprintf("Pearson r = %.3f\nHeld Q² = %.3f",stat$pearson,stat$Q2)
  ggplot(x,aes(me1,adult))+
    geom_hline(yintercept=0,colour=quiet,linewidth=.35)+geom_vline(xintercept=0,colour=quiet,linewidth=.35)+
    geom_point(size=if (complete) .8 else 1.15,alpha=if (complete) .18 else .48,
             colour=if (complete) "#7995a8" else blue,stroke=0)+
    geom_line(data=curve,aes(x,y),colour=gold,linewidth=.8)+
    geom_point(data=curve,aes(x,y),shape=21,fill=gold,colour="white",stroke=.55,size=2.7)+
    annotate("text",label=text,x=if (previous) -2.9 else 2.9,y=4.85,lineheight=1.2,
             hjust=if (previous) 0 else 1,vjust=1,colour=ink,fontface="bold",size=3.4)+
    scale_x_continuous(limits=c(-3.1,3.1),breaks=-3:3,expand=expansion(0))+
    scale_y_continuous(limits=c(-3.5,5.4),breaks=-3:5,expand=expansion(0))+
    labs(title=title,subtitle=subtitle,x="H3K27me1 log2 fold change",y="H3K27me3 log2 fold change")+style
}

# 29mp08.2  Keep no-call genes in the percentage denominator ----
bars <- melt(quarters,id.vars=c("quartile","total"),measure.vars=c("gain","other","loss"),
         variable.name="event",value.name="n")
bars[,percent:=100*n/total]
quarters[,label:=sprintf("%d / %d",gain,loss)]
ticks <- paste0(c("Low","Q2","Q3","High")," (",quarters$total,")")
prediction[,row:=3:0]
prediction[,highlight:=scope=="long"]

# 29mp08.3  Retain the superseded annotation positions and descriptions ----
for (previous in c(FALSE,TRUE)) {
  a <- scatter("all","A   All measured coding spans","17,332 genes. Orange points are means within ten H3K27me1 bins.",previous)
  b <- scatter("long_expressed","B   Expressed genes at least 100 kb long","1,471 genes from the same experiments, shown on the same axes.",previous)
  title <- if (previous) "C   Large H3K27me3 increases cluster in the low quarter" else
                            "C   H3K27me3 gains favor the low quarter"
  axis <- if (previous) "Adult H3K27me3 calls in H3K27me1 quarters" else "H3K27me3 calls by H3K27me1 change quarter"
  c_panel <- ggplot(bars,aes(percent,3-quartile,fill=event))+
      geom_col(position=position_stack(reverse=TRUE),orientation="y",width=.62,colour="white",linewidth=.3)+
      geom_text(data=quarters,aes(x=103,y=3-quartile,label=label),inherit.aes=FALSE,hjust=0,size=3.4)+
      annotate("text",x=103,y=3.5,label="Gain / loss",hjust=0,size=3.25,colour=quiet)+
      scale_fill_manual(values=c(gain=purple,other="#DFE7ED",loss=blue),labels=c("Gain","No call","Loss"))+
      scale_x_continuous(limits=c(0,129),breaks=seq(0,100,25),labels=function(x)paste0(x,"%"),expand=expansion(0))+
      scale_y_continuous(breaks=0:3,labels=rev(ticks),limits=c(-.52,3.74))+
      labs(title=title,subtitle="Gene counts appear in parentheses. Calls use FDR < 0.05.",x=axis,y=NULL)+
      style+theme(panel.grid.major=element_blank())
  labels <- c(if (previous) "All genes" else "All measured","Short, expressed","Long, expressed","Within long genes")
  d_panel <- ggplot(prediction,aes(Q2,row,colour=highlight))+
      geom_vline(xintercept=0,colour=quiet,linewidth=.4)+
      geom_segment(aes(x=chr_lo,xend=chr_hi,yend=row),linewidth=1,lineend="round")+
      geom_point(size=2.9)+geom_text(aes(x=chr_hi+.014,label=sprintf("%.3f",Q2)),hjust=0,size=3.5)+
      scale_colour_manual(values=c(ink,blue),guide="none")+
      scale_y_continuous(limits=c(-.52,3.74),breaks=0:3,labels=rev(labels))+
      scale_x_continuous(limits=c(-.015,.55),breaks=(0:5)/10)+
      labs(title="D   Prediction varies with the genomic unit",
           subtitle="Mean log counts with 95% chromosome intervals.",x="Q² on held autosomes",y=NULL)+
      style+theme(panel.grid.major.y=element_blank())
  heading <- "H3K27me1 predicts H3K27me3 change more strongly across long genes"
  chart <- (a+b)/(c_panel+d_panel)+
     plot_annotation(title=heading,
       subtitle=paste0(if (previous) "Earlier figure labels   ·   " else "",
           "Adult cerebellum, Bap1 mutant relative to control. Four preparations per genotype for each mark."),
       caption=paste("A–C use collection-adjusted edgeR estimates. D predicts the local or gene response from H3K27me1 change alone.",
         "The within-gene comparison uses 11,509 internal blocks in 1,451 genes. Read depth and chromatin state also vary with gene length.",sep="\n"),
       theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(size=17,face="bold",colour=ink),
          plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(hjust=0,size=10,colour=quiet),
          plot.margin=margin(15,19,14,19)))
  file <- if (previous) "methyl_genes_earlier.pdf" else "methyl_genes.pdf"
  ggsave(file.path(out,file),chart,width=15.5,height=10.6,device=cairo_pdf,bg="white")
  if (!previous) ggsave(file.path(out,"methyl_genes.png"),chart,width=15.5,height=10.6,dpi=160,bg="white")
}
cat("Saved the final and earlier label sets in",out,"\n")
