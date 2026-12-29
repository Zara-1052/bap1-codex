# 25_assays/section_25s_polycomb_figure.R
# Do paired losses at Polycomb-related regions depend on the region set?
# Unit: a numbered pair in panels A–E and a collection date in F.
# Inputs: 25h raw effects and 25q peak-selection sensitivity.
# Outputs: tables/plots/polycomb_*.tsv and figures/polycomb_classes.*
# with the older all-four-pair and final reported displays separately.
# Working directory: research/R
# Rscript 25_assays/section_25s_polycomb_figure.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
root <- assay_root
out <- file.path(root,"plots")
fig <- assay_figures
dir.create(out,showWarnings=FALSE)
dir.create(file.path(fig,"historical"),showWarnings=FALSE,recursive=TRUE)
effects <- fread(file.path(root,"pairs/pair_table.tsv"))[route=="pairs"]
selection <- fread("25_assays/tables/selection/me3_selection_check.tsv")
marks <- c(H2AK119ub_adult_reference="A  Adult H2AK119ub",H2AK119ub_P12="B  P12 H2AK119ub",
           RING1B_adult="C  Adult RING1B",H3K27me3_adult="D  Adult H3K27me3",H3K27me3_P12="E  P12 H3K27me3")
classes <- c(me3_only="H3K27me3-only domains",hox="Hox clusters",ov_down="DiffBind H2AK119ub down",
             ov_up="DiffBind H2AK119ub up",active="Control active sites",quiet="Quiet chromatin")
shade <- c("#2169A7","#2169A7","#087967","#B54922","#B54922","#B54922")
regions <- c(ctrl_adult="Adult control peaks",me3late2022="2022 peak regions",
             p12_ctrl="P12 control peaks",mut_adult="Mutant-defined peaks")

# 25s.1  Keep the sensitivity markers separate from the primary mean ----
# The earlier release averaged four RING1B pairs. The current comparison
# uses 260810 alone. Both retain observations from the other preparation.
rows <- list()
for (v in c("readable","recorded","pooled")) {
  frame <- if (v=="readable") "readable" else "reported"
  x <- effects[release==frame]
  d <- melt(x,id.vars=c("assay","unit","primary"),measure.vars=names(classes),
            variable.name="group",variable.factor=FALSE)
  d[,included:=primary | v=="pooled"]
  d[,class:=unname(classes[group])]
  d[,panel:=unname(marks[assay])]
  rows[[v]] <- d
}
data <- rbindlist(rows,idcol="version")
average <- data[,.(mean=mean(value),min=min(value),max=max(value),n_units=.N),
                by=.(version,panel,assay,class,included)]
print(average[assay=="RING1B_adult" & class=="Hox clusters"])
panel_f <- selection[,.(date,set,region=unname(regions[set]),value=domain_minus_quiet)]
means_f <- panel_f[,.(mean=mean(value),dates=.N),by=region]
write_precise(data,file.path(out,"polycomb_points.tsv"))
write_precise(average,file.path(out,"polycomb_means.tsv"))
write_precise(panel_f,file.path(out,"polycomb_selection.tsv"))
write_precise(means_f,file.path(out,"polycomb_selection_means.tsv"))

# 25s.2  Plot all pairs and the separate peak definitions ----
# Show every date on the original signed scale. No confidence limits
# or inferences of absolute molecule numbers enter these plots.
theme_class <- theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),
   panel.grid.major.y=element_blank(),axis.text=element_text(color="#374151"),
   plot.title=element_text(size=11,face="bold"),plot.margin=margin(7,9,7,9))
one_mark <- function(k,v) {
  a <- names(marks)[k]
  d <- data[assay==a & version==v]
  m <- average[assay==a & version==v & included==TRUE]
  d[,label:=factor(class,levels=rev(classes))]
  m[,label:=factor(class,levels=rev(classes))]
  stopifnot(all(d$value>=-1.45 & d$value<=1.15))
  title <- paste0(marks[k]," (",unique(m$n_units)," pairs)")
  if (a=="RING1B_adult" && v!="pooled") title <- "C  Adult RING1B (3 primary pairs)"
  ggplot(d,aes(value,label))+
    geom_vline(xintercept=0,color="grey55",linewidth=.4)+
    geom_point(aes(fill=included),shape=21,color=shade[k],stroke=.7,size=2.1,alpha=.7)+
    scale_fill_manual(values=c("TRUE"=shade[k],"FALSE"="white"))+
    geom_segment(data=m,aes(x=mean,xend=mean,y=as.numeric(label)-.24,yend=as.numeric(label)+.24),
                 linewidth=.9,color=shade[k],inherit.aes=FALSE)+
    coord_cartesian(xlim=c(-1.45,1.15))+
    labs(x="Log2 mutant / control share",y=NULL,title=title)+
    theme_class+theme(legend.position="none",
      axis.text.y=if(k %in% c(1L,4L)) element_text() else element_blank())
}
panel_f[,label:=factor(region,levels=rev(regions))]
means_f[,label:=factor(region,levels=rev(regions))]
stopifnot(all(panel_f$value>=-.6 & panel_f$value<=.1))
last <- ggplot(panel_f,aes(value,label))+
  geom_vline(xintercept=0,color="grey55",linewidth=.4)+
  geom_point(color=shade[6],size=2.2,alpha=.6)+scale_y_discrete(position="right")+
  geom_segment(data=means_f,aes(x=mean,xend=mean,y=as.numeric(label)-.22,yend=as.numeric(label)+.22),
               linewidth=.9,color=shade[6],inherit.aes=FALSE)+
  coord_cartesian(xlim=c(-.6,.1))+
  labs(title="F  Adult H3K27me3 by peak set",x="Domain minus quiet change (log2)",y=NULL)+theme_class
for (v in names(rows)) {
  panels <- lapply(1:5,one_mark,v=v)
  subtitle <- if (v=="pooled") "Earlier analysis pooling both RING1B dates." else
      "Open markers identify the 260430 RING1B pair excluded from the mean."
  qualifier <- if (v=="readable") "Only readable bins contribute to the peak overlays." else
      "This display uses the original overlay numerator."
  combined <- wrap_plots(c(panels,list(last)),ncol=3)+
    plot_annotation(title="Polycomb-related shares in adult and P12 cerebellum",
      subtitle=paste("A–E show numbered pairs. F shows three collection dates.",subtitle),
      caption=paste("Bars show means.",qualifier,
                    "Library enrichment differs between RING1B pairs. Raw losses alone cannot establish a genotype effect."),
      theme=theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=10),
                  plot.caption=element_text(hjust=0,size=9),plot.margin=margin(12,12,10,12)))
  target <- if(v=="readable")"polycomb_classes" else paste0("historical/polycomb_classes_",v)
  ggsave(file.path(fig,paste0(target,".pdf")),combined,width=13,height=7.6,device=cairo_pdf)
  ggsave(file.path(fig,paste0(target,".png")),combined,width=13,height=7.6,dpi=160)
}
cat("Saved Polycomb figure data in",out,"and figures in",fig,"\n")
