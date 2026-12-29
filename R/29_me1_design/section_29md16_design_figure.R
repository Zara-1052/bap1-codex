# 29_me1_design/section_29md16_design_figure.R
# How does differential selection affect the principal component display and genotype model?
# Unit    an individual library, count of genes per hexagon, or number of supported changes
# Inputs  29md15 saved PCA coordinates, hexagons and four gene-level model summaries
# Outputs 29_me1_design/figures/ me1_design.pdf and .png and an earlier labeling variant
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md16_design_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
input <- "29_me1_design/tables"
out <- "29_me1_design/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- fread(file.path(input,"pca_plot_points.tsv"),dec=".")
axes <- fread(file.path(input,"pca_plot_axes.tsv"),dec=".")
hex <- fread(file.path(input,"hex_vertices.tsv.gz"),dec=".")
cohort <- fread(file.path(input,"collection_labels.tsv"),dec=".")
counts <- fread(file.path(input,"model_bars.tsv"),dec=".")
ink <- "#132B43"
quiet <- "#496075"
blue <- "#0C6C80"
plum <- "#923660"
scale <- c(ctrl=blue,mut=plum)
style <- theme_minimal(base_family="DejaVu Sans",base_size=11.5) +
  theme(plot.title.position="plot",plot.title=element_text(size=13,face="bold"),
   plot.subtitle=element_text(colour=quiet,size=10.5,margin=margin(b=10)),
   text=element_text(colour=ink),axis.text=element_text(colour=ink),axis.title=element_text(size=10.5),
   legend.title=element_blank(),legend.position="bottom",legend.margin=margin(0,0,0,0),
   panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#E1E9ED",linewidth=.35),
   plot.margin=margin(10,16,10,16))

# 29md16.1  Plot the two PCA selections with the same colors and symbols ----
sample_plot <- function(id,title,subtitle,wide,tall) {
  x <- d[selection==id]
  stat <- axes[selection==id]
  x[,tx:=pc1+diff(wide)*dx/325]
  x[,ty:=pc2+diff(tall)*dy/155]
  ggplot(x,aes(pc1,pc2,colour=condition))+
      geom_hline(yintercept=0,colour=quiet,linewidth=.4)+geom_vline(xintercept=0,colour=quiet,linewidth=.4)+
      geom_point(aes(shape=age),size=3.5)+
      geom_text(aes(x=tx,y=ty,label=rep),fontface="bold",size=3,show.legend=FALSE)+
      scale_colour_manual(values=scale,labels=c("Control","Mutant"))+
      scale_shape_manual(values=c(P63=16,P78=15))+
      coord_cartesian(xlim=wide,ylim=tall,expand=FALSE)+
      labs(x=sprintf("PC1 (%.1f%% of variation)",100*stat$pc1),
          y=sprintf("PC2 (%.1f%%)",100*stat$pc2),title=title,subtitle=subtitle)+style
}
a <- sample_plot("all","A   All 19,633 reported autosomal intervals",
      "PC1 separates the collections. PC2 separates genotypes.",c(-128,117),c(-53,59))
b <- sample_plot("archive","B   The 780 significant intervals in the archive",
      "PC1 now separates genotypes. Both axes closely track the source PCA.",c(-20,22),c(-9.1,9.1))

# 29md16.2  Compare the same genes across dates and count model definitions ----
labels <- c("Genotype only","+ Collection","+ Collection and sex","Collection and sex, TMM")
bars <- melt(counts,id.vars="position",measure.vars=c("loss","gain"),variable.name="direction",value.name="n")
bars[,x:=ifelse(direction=="loss",-n,n)]
bars[,label:=format(n,big.mark=",",trim=TRUE)]
plain <- function(x) format(x,big.mark=",",trim=TRUE)
for (earlier in c(FALSE,TRUE)) {
  desc <- if (earlier) "17,302 coding genes meet the count requirement at both ages." else
       sprintf("%s genes, r = %.2f. Of %s called at both ages, %s agree in sign.",
          plain(cohort$n_both),cohort$pearson,plain(cohort$both_selected),plain(cohort$same_both))
  c_panel <- ggplot(hex,aes(x,y,group=bin,fill=count))+
      geom_polygon(colour=NA)+geom_hline(yintercept=0,colour=quiet,linewidth=.3)+
      geom_vline(xintercept=0,colour=quiet,linewidth=.3)+
      scale_fill_gradientn(colours=c("#B8CFD8","#549DA6","#125865","#0B3147"),trans="log10",
                           name="Genes per bin",breaks=c(1,10,100))+
      coord_cartesian(xlim=c(-3.7,4.1),ylim=c(-3.1,3.25),expand=FALSE)+
      labs(title="C   Genotype effects across collections",subtitle=desc,
           x="P63 log2(mutant / control)",y="P78 log2(mutant / control)")+
      style+theme(legend.position="right",legend.title=element_text(size=9))
  if (earlier) c_panel <- c_panel+annotate("text",x=-3.55,y=3.12,hjust=0,vjust=1,colour=ink,size=3.2,
            label=sprintf("Pearson r = %.2f\n%s / %s agree in sign\namong calls at both ages",
                          cohort$pearson,plain(cohort$same_both),plain(cohort$both_selected)))
  d_panel <- ggplot(bars,aes(x,position,fill=direction))+
      geom_col(width=.44,orientation="y")+geom_vline(xintercept=0,colour=ink,linewidth=.5)+
      geom_text(aes(label=label,x=x+sign(x)*90,hjust=as.numeric(x<0)),size=3.3,
                fontface="bold",colour=ink,show.legend=FALSE)+
      scale_fill_manual(values=c(loss=blue,gain=plum),labels=c("Decreased","Increased"))+
      scale_x_continuous(breaks=seq(-3000,4500,1500),labels=function(x)plain(abs(x)),limits=c(-3850,5300))+
      scale_y_continuous(breaks=0:3,labels=rev(labels),limits=c(-.55,3.55))+
      labs(title=if (earlier) "D   The model changes how many genes pass" else "D   Genes at FDR < 0.05 in each model",
        subtitle="17,936 coding genes in each test family. All models include genotype.",
        x=if (earlier) "Genes at FDR < 0.05" else NULL,y=NULL)+style+
      theme(panel.grid.major.y=element_blank())
  figure <- (a+b)/(c_panel+d_panel)+plot_annotation(
      title="H3K27me1 variation depends on which intervals enter the PCA",
      subtitle="Adult cerebellum. Four controls and four Bap1 mutants. A and B use the same mapped fragments.",
      caption=paste("Labels 1 and 2 are P63. Labels 3 and 4 are P78. Only library 2 in each genotype is female. Age coincides with collection date.",
       "PCA uses log2 depth-normalized fragment counts floored at one before the log. C and D use edgeR on disjoint coding spans and mapped depth unless marked TMM.",sep="\n"),
      theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(size=18,face="bold",colour=ink),
           plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(hjust=0,size=9.7,colour=quiet),
           plot.margin=margin(15,18,13,18)))
  name <- if (earlier) "me1_design_earlier.pdf" else "me1_design.pdf"
  ggsave(file.path(out,name),figure,device=cairo_pdf,width=16,height=10.6,bg="white")
  if (!earlier) ggsave(file.path(out,"me1_design.png"),figure,width=16,height=10.6,dpi=155,bg="white")
}
cat("Saved the PCA and two collection panels in",out,"\n")
