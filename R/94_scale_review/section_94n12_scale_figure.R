# 94_scale_review/section_94n12_scale_figure.R
# Do the apparent domain change and loss-class change have an identified sign?
# Unit    A four-date class mean or a specified background fraction.
# Inputs  94n08 means with restored starts and readable numerators,
#         94n09 epitope-to-total model and boundaries.
# Outputs 94_scale_review/tables/plot_{means,background,crossings}.tsv,
#         figures/scale_choice.pdf.
# From research/R in mariner_env run
# Rscript 94_scale_review/section_94n12_scale_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("94_scale_review/scale_inputs.R")
changes <- read_scale("totals.tsv")
limits <- read_scale("background_boundary.tsv")
scales <- c(lab="Lab percentile",depth="Depth",rle="15 kb RLE",tmm="15 kb trimmed mean")
colors <- c("Lab percentile"="#91452E","Depth"="#566679","15 kb RLE"="#00766E","15 kb trimmed mean"="#295AB0")
names_class <- c(ov_up="Called gains",active="Active sites",quiet="Quiet chromatin",
                 me3_only="H3K27me3 only",ov_down="Called losses")
file <- file.path(figures,"scale_choice.pdf")

# 1. Scale changes add a common offset in each collection. Show every
# estimate on one axis, preserving the two near-identical background
# contrasts. The extremes are different assumptions, not error bars.
d <- subset(changes,version=="both" & scale %in% names(scales))
d$method <- factor(unname(scales[d$scale]),levels=names(colors))
d$label <- factor(unname(names_class[d$field]),levels=rev(unname(names_class)))
stopifnot(nrow(d)==20L,!anyNA(d$label),!anyNA(d$method))
save_scale(d,"plot_means.tsv")
print(subset(d,field=="me3_only"))
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
   panel.grid.major=element_line(colour="#E0E7EC",linewidth=.35),
   plot.title=element_text(face="bold",size=13.5,colour="#163249"),
   plot.subtitle=element_text(colour="#465968",size=10.5),
   legend.position="top",legend.justification="left",legend.title=element_blank(),
   legend.margin=margin(0,0,0,0),plot.margin=margin(7,12,5,12),
   axis.text=element_text(colour="#243B4F"))
first <- ggplot(d,aes(total,label,colour=method,shape=method))+
   geom_vline(xintercept=0,linewidth=.55,colour="#80919D")+
   geom_point(size=2.5,position=position_dodge(width=.57,orientation="y"))+
   scale_shape_manual(values=c(16,15,17,18))+
   scale_colour_manual(values=colors)+
   scale_x_continuous(breaks=seq(-.75,1,.25),limits=c(-.85,1.02))+
   labs(title="A    The inferred direction in H3K27me3-only domains depends on the scale",
        subtitle="Equal weights for four dates. Quiet chromatin and domains move together under each assumption.",
        x="Implied change in reads per genome (log2 mutant/control)",y=NULL)+
   style+theme(panel.grid.major.y=element_blank())

# 2. The control background fraction is unknown. Hold the per-genome
# background fixed, vary the epitope rise, and track the change in
# the peaks called as losses on the laboratory differential scale.
where <- subset(limits,version=="both")
grid <- do.call(rbind,lapply(seq_len(nrow(where)),function(i) {
  b <- seq(0,.8,.002)
  F <- where$F[i]
  x <- log2(F*(1-b)+b)
  data.frame(b,F,x,share=where$share[i],change=where$share[i]+x)
}))
save_scale(grid,"plot_background.tsv")
save_scale(where,"plot_crossings.tsv")
print(where)
ink <- c("1.5"="#A64724","2"="#00766E","3"="#295AB0")
second <- ggplot(grid,aes(x=b,y=change,colour=factor(F)))+
    geom_hline(yintercept=0,linewidth=.55,colour="#80919D")+
    geom_line(linewidth=.9)+
    geom_point(data=where,aes(x=largest_b,y=0),size=2.8)+
    geom_text(data=where,aes(x=largest_b,y=0,label=sprintf("%.1f%%",100*largest_b)),
              nudge_y=.09,size=3.4,hjust=0.15,show.legend=FALSE)+
    scale_colour_manual(values=ink,labels=c("1.5× epitope","2× epitope","3× epitope"))+
    scale_x_continuous(breaks=seq(0,.8,.2),limits=c(0,.84),labels=scales::label_percent(accuracy=1))+
    labs(title="B    An epitope increase can coexist with a lower mean for called losses",
         subtitle="Points show the background fraction at which the average change in the loss class reaches zero.",
         x="Assumed background fraction of control reads",
         y="Change in called losses\n(log2 mutant/control)")+style
caption <- "Adult H2AK119ub. Panel B holds background per genome and capture efficiency constant. The folds are scenarios."
figure <- (first / second)+plot_annotation(caption=caption,
  theme=theme(plot.caption=element_text(size=9.5,colour="#465968",hjust=0,margin=margin(3,12,8,12))))
ggsave(file,figure,width=10.7,height=8.2,device=grDevices::cairo_pdf)
cat("Saved the source tables in",tables,"and",file,"\n")
