# 76_tet_controls/section_76d_control_figure.R
# Can WT choice and the nonnegative constraint explain different apparent responses?
# Unit: a matched group of anchors or genes, with equal weight per region.
# Inputs: 76c technical estimates at the six-channel dyad intersection.
# Outputs: 76_tet_controls/tables/technical_plot.tsv and figures/technical.{pdf,png}
# Working directory: research/R
# Rscript 76_tet_controls/section_76d_control_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "76_tet_controls"
out <- file.path(folder,"figures")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
file <- file.path(folder,"tables/technical_plot.tsv")
data <- data.table::fread(file.path(folder,"tables/technical.tsv.gz"),data.table=FALSE,na.strings="NA")
blue <- "#225D8D"
ink <- "#162D41"
colors <- c(blue,"#AA492A",blue,"#11746B","#657583")

# 1. Both panels use the same dyads, anchors and genes. Separate
# controls in A show variation under two comparisons
# with the same TKO. In B pool WT counts before taking differences.
groups <- data.frame(group=c(rep("pc_late",3),"long_both"),
       window=c("core","flank","spatial","body"),
       label=c("Center","Flanks","Center − flanks","Long genes"),row=0:3)
comparisons <- data.frame(signal=c("delta_h_wt1","delta_h_wt2","delta_h","delta_clip","delta_pub"),
    assay=c("TKO − WT1","TKO − WT2","Signed","Set negatives to zero","Published tracks"),
    panel=c("A","A","B","B","B"),offset=c(-.122,.122,-.244,0,.244),colour=colors)
points <- data %>% filter(mode=="r1_or_r2",weight=="region",layer=="dyad",
                      support=="six",control=="both") %>%
  inner_join(groups,by=c("group","window"),relationship="many-to-one") %>%
  inner_join(comparisons,by="signal",relationship="many-to-one") %>%
  mutate(y=row+offset,annotation=sprintf("%+.2f",estimate),position=hi+.22)
stopifnot(nrow(points)==20L,!anyDuplicated(points[c("signal","row")]))
print(points[c("panel","label","assay","regions","estimate","lo","hi")])
write_precise(points,file)

# 2. Draw from the saved rows alone. Retain the recorded x scales
# and the original offsets within each group. The
# horizontal line separates the long-gene comparison from peaks.
values <- read.delim(file,colClasses=c(annotation="character"))
stopifnot(identical(values$annotation,sprintf("%+.2f",values$estimate)))
panel_plot <- function(tag,title,limits) {
  d <- values[values$panel==tag, ]
  levels <- unique(d[c("assay","offset","colour")])
  levels <- levels[order(levels$offset), ]
  palette <- setNames(levels$colour,levels$assay)
  d$assay <- factor(d$assay,levels=levels$assay)
  labels <- unique(d[c("row","label")])
  ggplot(d,aes(colour=assay))+
     geom_vline(xintercept=0,colour="#85949B",linetype="dashed",linewidth=.42)+
     geom_hline(yintercept=2.53,colour="#CCD8DB",linewidth=.45)+
     geom_segment(aes(x=lo,xend=hi,y=y,yend=y),linewidth=.7,show.legend=FALSE)+
     geom_point(aes(estimate,y),size=2.45)+
     geom_text(aes(x=position,y=y,label=annotation),hjust=0,size=3.15,show.legend=FALSE)+
     scale_colour_manual(values=palette)+
     scale_y_reverse(breaks=labels$row,labels=if (tag=="A") labels$label else NULL,
                     limits=c(3.51,-.51),expand=c(0,0))+
     coord_cartesian(xlim=limits,expand=FALSE,clip="off")+
     labs(x="5hmCG difference (percentage points)",y=NULL,title=title,colour=NULL)+
     theme_classic(base_size=11)+
     theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text=element_text(colour=ink),
       axis.text.y=element_text(size=10.5,margin=margin(r=8)),axis.line.x=element_line(linewidth=.37,colour="#75808A"),
       plot.title=element_text(colour=ink,face="bold",size=12),plot.margin=margin(8,15,8,6),
       legend.position="top",legend.justification="left",legend.key.width=unit(12,"pt"),
       legend.margin=margin(0,0,6,0),legend.text=element_text(colour=ink,size=9.8))
}
a <- panel_plot("A","A    Compare controls separately",c(-4.5,9))
b <- panel_plot("B","B    Combine controls and vary estimation",c(-4.5,13))
sizes <- unique(values[c("group","regions")])
subtitle <- sprintf("Adult Purkinje cells   /   %s late-accessible sites and %s long genes   /   Same CpGs in all six raw channels",
    format(sizes$regions[sizes$group=="pc_late"],big.mark=","),sizes$regions[sizes$group=="long_both"])
plot <- (a+b)+plot_annotation(title="How the control and estimator affect the TKO comparison",
    subtitle=subtitle,caption=paste(
      "A uses signed BS − OxBS per dyad. B pools WT counts by channel and tests setting negative estimates to zero before averaging.",
      "Bars show 95% chromosome intervals. One TKO pair. Q20 applies to all raw counts, with R1 preferred over R2 on each strand.",sep="\n"),
    theme=theme(plot.title=element_text(face="bold",size=17,colour=ink),
        plot.subtitle=element_text(colour="#476073",size=11),plot.margin=margin(14,16,14,16),
        plot.caption=element_text(hjust=0,size=10,colour=ink)))
ggsave(file.path(out,"technical.pdf"),plot,width=12,height=5.95,device=cairo_pdf)
ggsave(file.path(out,"technical.png"),plot,width=12,height=5.95,dpi=160)
cat("Saved figure in",out,"and plotted rows in",file,"\n")
