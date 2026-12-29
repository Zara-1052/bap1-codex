# 94_chipseeker/section_94c22_promoter_figure.R
# Which comparisons support different statements about the same peaks?
# Unit    A class-specific promoter share or four-class total variation distance.
# Inputs  The 94c07 location contrasts, 94c17 workbook distances and 94c18 age contrasts.
# Outputs 94_chipseeker/tables/{plot_promoters,plot_composition}.tsv
#         and 94_chipseeker/figures/promoters_and_composition.pdf.
# From research/R in mariner_env run
# Rscript 94_chipseeker/section_94c22_promoter_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("94_chipseeker/annotation_files.R")
labels <- c(adult_H2AK119ub="H2AK119ub",adult_ATAC="ATAC")
colors <- c("Gain"="#006C93","Below threshold"="#536171","Loss"="#B04B17")
classes <- c(up="Gain",inv="Below threshold",down="Loss")
file <- file.path(figure_dir,"promoters_and_composition.pdf")

# 1. Take one row per assay at the measured summit, keeping all
# primary chromosomes. Each denominator counts peaks in that class.
all <- read_summary("contrasts.tsv.gz")
d <- subset(all,label %in% names(labels) & gen=="B" & bins=="coarse" &
        category=="Promoter" & geometry=="lab_summit" & tss==1000 & chromset=="chr1-19,X")
stopifnot(nrow(d)==length(labels))
print(d[c("label","k_up","n_up","k_down","n_down","k_inv","n_inv")])
promoters <- do.call(rbind,lapply(names(classes),function(z) {
  field <- paste0("share_",z)
  data.frame(assay=unname(labels[d$label]),direction=classes[[z]],
      promoter=d[[paste0("k_",z)]],tested=d[[paste0("n_",z)]],
      percent=100*d[[field]],lo=100*d[[paste0(field,"_lo")]],hi=100*d[[paste0(field,"_hi")]])
}))
promoters$assay <- factor(promoters$assay,levels=unname(labels))
promoters$direction <- factor(promoters$direction,levels=rev(unname(classes)))
write_precise(promoters,file.path(table_dir,"plot_promoters.tsv"))
print(promoters)
style <- theme_minimal(base_size=11)+theme(
  panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
  panel.grid.major.x=element_line(colour="#DFE6EA",linewidth=.4),
  axis.title.y=element_blank(),axis.text.y=element_text(colour="#172E43"),
  plot.title=element_text(size=13,face="bold",colour="#172E43"),
  plot.subtitle=element_text(size=10.5,colour="#33465B"),
  strip.text=element_text(face="bold",colour="#172E43",size=11),
  panel.spacing.x=grid::unit(20,"pt"),legend.position="none",
  plot.margin=margin(6,10,6,10))
first <- ggplot(promoters,aes(y=direction,x=percent,colour=direction))+
  geom_segment(aes(x=lo,xend=hi,yend=direction),linewidth=1)+
  geom_point(size=3)+geom_text(aes(x=hi+1.0,label=sprintf("%.1f%%",percent)),hjust=0,size=3.5)+
  facet_wrap(~assay,nrow=1)+scale_colour_manual(values=colors)+
  scale_x_continuous(limits=c(0,37),breaks=seq(0,30,10))+
  labs(title="A    Adult promoter shares depend on the comparison",
       subtitle="The promoter share is higher in ATAC gains than losses. It is highest in peaks below the FDR threshold.",
       x="Promoters among peaks in each class (%)")+style

# 2. Contrast the four-feature distance to each age's own reference
# class with the same class across ages. The age comparison deletes
# the same chromosome from both sets of animals.
within <- read_summary("workbook_effects.tsv")
between <- read_summary("workbook_distances.tsv")
same <- subset(within,grepl("^TV ",quantity))
other <- subset(between,!grepl("same-age",quantity))
same$comparison <- ifelse(startsWith(same$label,"P12"),"P12 vs below threshold","Adult vs below threshold")
other$comparison <- "Adult vs P12"
composition <- rbind(same,other)
composition$direction <- ifelse(grepl("down",composition$quantity),"Loss",
                        ifelse(grepl("up",composition$quantity),"Gain","Below threshold"))
composition <- composition[c("comparison","direction","quantity","est","lo","hi")]
composition$direction <- factor(composition$direction,levels=rev(unname(classes)))
composition$comparison <- factor(composition$comparison,
              levels=c("P12 vs below threshold","Adult vs below threshold","Adult vs P12"))
write_precise(composition,file.path(table_dir,"plot_composition.tsv"))
print(composition)
second <- ggplot(composition,aes(y=direction,x=est,colour=direction))+
  geom_segment(aes(x=lo,xend=hi,yend=direction),linewidth=1)+
  geom_point(size=3)+geom_text(aes(x=hi+.008,label=sprintf("%.3f",est)),hjust=0,size=3.2)+
  facet_wrap(~comparison,nrow=1)+scale_colour_manual(values=colors)+
  scale_y_discrete(drop=FALSE)+scale_x_continuous(limits=c(0,.325),breaks=c(0,.1,.2,.3))+
  labs(title="B    H3K27me3 feature composition shifts most across ages for gains",
       subtitle="Total variation measures the difference between two distributions. Identical shares give zero.",
       x="Total variation across promoter, exon or UTR, intron and distal categories")+style
caption <- paste("Tested peaks on chr1–19 and X. Gains and losses use FDR < 0.05. Promoters use the ±1 kb definition.",
   "Bars show 95% chromosome jackknife intervals. They describe variation across the genome within these experiments.",
   sep="\n")
figure <- (first / second)+plot_annotation(caption=caption,
       theme=theme(plot.caption=element_text(size=9.5,hjust=0,colour="#33465B",margin=margin(4,10,8,11))))
ggsave(file,figure,width=10.8,height=7.2,device=grDevices::cairo_pdf)
cat("Saved both plot tables in",table_dir,"and",file,"\n")
