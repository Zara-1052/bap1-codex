# 29_specificity/section_29sp19_assay_figure.R
# Do the quiet-reference assays lead to the same interpretation of the H3K36me3 change?
# Unit    one cohort, reference decile, or assumed component fraction
# Inputs  29sp18 saved position, ratio and curve tables
# Outputs 29_specificity/figures/ specificity.pdf and specificity.png
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp19_assay_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
inputs <- "29_specificity/tables"
out <- "29_specificity/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
means <- fread(file.path(inputs,"plotted_means.tsv"),colClasses=list(character="label"))
single <- fread(file.path(inputs,"plotted_libraries.tsv"))
gradient <- fread(file.path(inputs,"plotted_gradients.tsv"))
curves <- fread(file.path(inputs,"specificity_plot_curves.tsv"))
ink <- "#17293B"
quiet <- "#46586C"
colors <- c(ctrl="#107365",mut="#903665",P21="#435880",P7="#9E5A18")
marks <- c(k36me3="#903665",k36me2="#107365")
style <- theme_minimal(base_size=11.5,base_family="DejaVu Sans") +
  theme(text=element_text(colour=ink),plot.title.position="plot",
        plot.title=element_text(size=13,face="bold"),plot.subtitle=element_text(colour=quiet,size=10.5,
        margin=margin(b=11)),legend.title=element_blank(),legend.position="bottom",
        legend.margin=margin(2,0,0,0),panel.grid.minor=element_blank(),axis.title=element_text(size=10.5),
        panel.grid.major.x=element_blank(),axis.text=element_text(colour=ink),
        panel.grid.major.y=element_line(colour="#DFE8EB",linewidth=.35),plot.margin=margin(10,14,9,14))

# 29sp19.1  Compare the matched sites and the independent deciles ----
a <- ggplot(means,aes(x,ratio)) +
  geom_hline(yintercept=1,linetype=2,colour=quiet,linewidth=.4) +
  geom_errorbar(aes(ymin=chrom_low,ymax=chrom_high),width=.12,linewidth=.5,colour=ink) +
  geom_segment(aes(x=x-.19,xend=x+.19,yend=ratio),colour=ink,linewidth=.8) +
  geom_point(data=single,aes(fill=cohort),shape=21,colour="white",stroke=.5,size=3) +
  geom_text(aes(y=chrom_high+.12,label=label,colour=cohort),fontface="bold",size=3.6) +
  scale_colour_manual(values=colors,guide="none")+scale_fill_manual(values=colors,guide="none") +
  scale_y_continuous(limits=c(0,1.96),breaks=seq(0,1.5,.5)) +
  scale_x_continuous(limits=c(-.55,3.55),breaks=0:3,labels=c("Adult control\n6 CUT&RUN","Adult mutant\n6 CUT&RUN",
                        "P21 ChIP\n1 track","P7 ChIP\n1 track")) +
  labs(title="A   H3K27me3-rich windows",subtitle="200 RNA-poor sites relative to 124 expressed gene bodies.",
        x=NULL,y="H3K36me3 signal ratio") + style
b <- ggplot(gradient,aes(decile,relative,colour=cohort)) +
  geom_hline(yintercept=1,linetype=2,colour=quiet,linewidth=.4) +
  geom_line(linewidth=.75)+geom_point(size=2.1) +
  scale_colour_manual(values=colors,breaks=names(colors),
        labels=c("Adult control","Adult mutant","P21 ChIP","P7 ChIP")) +
  scale_y_continuous(limits=c(0,1.98),breaks=seq(0,1.5,.5)) +
  scale_x_continuous(breaks=1:10,limits=c(.75,10.25)) +
  labs(title="B   K36 across the H3K27me3 distribution",
     subtitle="1,477 RNA-poor sites ranked by P21 H3K27me3 ChIP.",
     x="H3K27me3 decile, lowest to highest",y="H3K36me3 signal ratio")+style

# 29sp19.2  Show the response to the hypothetical subtraction ----
# Re-rank at every percentage before estimating the held change.
# The dashed line marks the 30% scenario used in the three-mark
# comparison. Shading spans the two H3K27me3 library splits.
sensitivity <- function(name,title,subtitle,axis,limits) {
  d <- curves[endpoint==name]
  d[,low:=pmin(get("0"),get("1"))]
  d[,high:=pmax(get("0"),get("1"))]
  ggplot(d,aes(percent,mean,colour=mark)) +
     geom_hline(yintercept=0,colour=quiet,linewidth=.4) +
     geom_vline(xintercept=30,linetype=2,colour=quiet,linewidth=.4) +
     geom_ribbon(aes(ymin=low,ymax=high,fill=mark),alpha=.17,colour=NA) +
     geom_line(linewidth=.8)+geom_point(size=2) +
     scale_fill_manual(values=marks,guide="none") +
     scale_colour_manual(values=marks,breaks=names(marks),labels=c("H3K36me3","H3K36me2")) +
     scale_x_continuous(breaks=seq(0,100,20),limits=c(-2,102)) +
     scale_y_continuous(limits=limits) +
     labs(title=title,subtitle=subtitle,x="Assumed fraction of the reference ratio (%)",y=axis)+style
}
c_panel <- sensitivity("held_27","C   Sensitivity of the H3K27me3 response",
        "Rank 4,752 active H2AK119ub gains by each K36 change.",
        "Change in log2(high / low signal)",c(-1.26,.67))
d_panel <- sensitivity("held_rna","D   Sensitivity of local nuclear RNA",
        "The same selected sites evaluated in four held RNA pairs.",
        "Difference in change, log2 CPM",c(-.32,.32))
figure <- (a+b)/(c_panel+d_panel) +
  plot_annotation(title="H3K36me3 signal at RNA-poor loci differs between assays",
     subtitle="All cohorts use the same rounded 4 kb windows on mm10. The reference is the 3′ segment of each expressed gene.",
     caption=paste("A shows individual tracks and 95% chromosome intervals. The cohorts differ in age, cell purification and antibody.",
       "C and D subtract a hypothetical H3K27me3 component before ranking. Shading spans two library splits. A dashed line marks 30%.",
       "This sensitivity test cannot establish antibody cross-reactivity.",sep="\n"),
     theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(size=18,face="bold",colour=ink),
       plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(hjust=0,colour=quiet,size=10),
       plot.margin=margin(16,19,15,19)))
ggsave(file.path(out,"specificity.pdf"),figure,device=cairo_pdf,width=15,height=10.6,bg="white")
ggsave(file.path(out,"specificity.png"),figure,width=15,height=10.6,dpi=160,bg="white")
cat("Saved the full four-panel comparison in",out,"\n")
