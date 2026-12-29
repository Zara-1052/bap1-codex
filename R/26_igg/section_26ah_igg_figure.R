# 26_igg/section_26ah_igg_figure.R
# How much of the apparent similarity between the IgG tracks comes
# from the same unusual regions? Does it predict the ub response?
# Unit: one shared megabase. This is a new display of 26ag results.
# Inputs: 26ag complete window inputs and mask-specific correlations.
# Outputs: figures/quiet_shape.pdf and tables/plots/ point and label data.
# Working directory: research/R
# Rscript 26_igg/section_26ah_igg_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
root <- "26_igg/tables"
out <- file.path(root,"plots")
fig <- "26_igg/figures"
dir.create(out,showWarnings=FALSE)
dir.create(fig,showWarnings=FALSE)
scores <- fread(file.path(root,"matched/quiet_inputs.tsv.gz"))
tests <- fread(file.path(root,"matched/mb_shape_masked.tsv"))
direct <- scores[variant=="quiet_all"]
masked <- scores[variant=="quiet_minus_bl_cre"]
stopifnot(identical(direct$chrom,masked$chrom),identical(direct$mb,masked$mb))

# 26ah.1  Track the two largest IgG 1 values through the exclusion ----
# Hold the display range fixed between panels A and B. Highlight the
# same genomic windows in panel C, which measures a separate antibody.
observations <- rbind(direct[,.(panel="A",chrom,mb,x=l1,y=l2)],
        masked[,.(panel="B",chrom,mb,x=l1,y=l2)],
        masked[,.(panel="C",chrom,mb,x=arithmetic,y=ubmap)])
highlight <- direct[order(-l1)][1:2,.(chrom,mb,label=paste0(chrom,"  ",mb," Mb"))]
observations[highlight,on=.(chrom,mb),label:=i.label]
notes <- data.table(panel=c("A","B","C"),title=c("All quiet bins","After exclusions","After exclusions"),
        r=c(tests[variant=="quiet_all",r_igg1_igg2],tests[variant=="quiet_minus_bl_cre",r_igg1_igg2],
            tests[variant=="quiet_minus_bl_cre",r_mean_vs_map]))
notes[,subtitle:=sprintf("Pearson r = %.3f",r)]
write_precise(observations,file.path(out,"quiet_points.tsv.gz"))
write_precise(notes,file.path(out,"quiet_correlations.tsv"))
print(observations[!is.na(label)])

# 26ah.2  Revisit the shared regions on the H2AK119ub map ----
# Panel C uses the log of the arithmetic mean of the IgG enrichments.
# Its horizontal scale is different to show the masked distribution.
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
      plot.title=element_text(size=11,face="bold"),plot.subtitle=element_text(size=10))
draw <- function(letter) {
  d <- observations[panel==letter]
  text <- notes[panel==letter]
  ggplot(d,aes(x,y))+geom_point(alpha=.34,size=.7,colour="#20639B")+
    geom_point(data=d[!is.na(label)],aes(shape=label),size=2.6,colour="#B33D0E")+
    scale_shape_manual(values=c(17,15),name=NULL)+
    labs(title=paste(letter," ",text$title),subtitle=text$subtitle)+style
}
diagonal <- geom_abline(slope=1,intercept=0,linewidth=.36,colour="#555555")
limits <- range(direct$l1,direct$l2,masked$l1,masked$l2)+c(-.15,.15)
fixed <- coord_cartesian(xlim=limits,ylim=limits)
axes <- labs(x="IgG 1 enrichment (log2)",y="IgG 2 enrichment (log2)")
a <- draw("A")+diagonal+fixed+axes
b <- draw("B")+diagonal+fixed+axes
p3 <- draw("C")+labs(x="Mean IgG enrichment (log2)",y="H2AK119ub mutant/control (log2)")
display <- (a+b+p3+plot_layout(guides="collect")+
    plot_annotation(title="A few shared regions dominate the unmasked IgG correlation",
         caption=paste("Each point is a 1 Mb window with at least 200 kb of quiet sequence after excluding the laboratory blacklist and Cre regions.",
          "A and B use the same axes. C compares the masked profile with the mean log2 share change on four collection dates.",sep="\n"),
         theme=theme(plot.title=element_text(size=15,face="bold"),plot.caption=element_text(size=9,hjust=0)))) &
    theme(legend.position="bottom")
for (ext in c("pdf","png")) ggsave(file.path(fig,paste0("quiet_shape.",ext)),display,width=12.2,height=5.3,
                                     dpi=180,device=if(ext=="pdf") cairo_pdf else "png")
cat("Saved the new quiet profile figure in",fig,"\n")
