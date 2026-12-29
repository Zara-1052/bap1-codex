# 67_snp_blocks/section_67n7_atac_figure.R
# How does the same library compare on genetic mixture and chromatin response?
# Unit    One adult ATAC library, or one depth stratum within the mutant panel.
# Inputs  67n3 leave-one-out summaries, 67n5 mixture windows, 67n6 conditional peak support.
# Outputs 67_snp_blocks/figures/atac_mut1.pdf and tables/atac_plot_{library,strata}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67n7_atac_figure.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
out <- "67_snp_blocks/tables"
figure <- "67_snp_blocks/figures/atac_mut1.pdf"
positions <- read.delim(file.path(out,"atac_loo_positions.tsv"))
windows <- read.delim(file.path(out,"atac_mixture_summary.tsv"))
strata <- read.delim(file.path(out,"atac_strata_counts.tsv"))
target <- "ATACmut1"
ink <- c("other"="#365b74","target"="#aa3a23")

# 1. Use all measured windows in the denominator. In the response
# panel a horizontal interval shows selected-contrast quartiles.
# The ratios reuse many genomic features and are correlated.
libraries <- merge(windows,positions,by="lib")
stopifnot(nrow(libraries)==12L,!anyDuplicated(libraries$lib))
libraries$percent <- 100*libraries$intermediate_all
libraries$group <- ifelse(libraries$lib==target,"target","other")
libraries$lib <- factor(libraries$lib,levels=rev(libraries$lib))
write_precise(libraries,file.path(out,"atac_plot_library.tsv"))
common <- theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),
  panel.grid.major.y=element_blank(),legend.position="none",axis.title.y=element_blank(),
  plot.title=element_text(face="bold",size=11),plot.subtitle=element_text(size=9,colour="#384754"))
genetics <- ggplot(libraries,aes(x=percent,y=lib,colour=group))+
  geom_segment(aes(x=0,xend=percent,yend=lib),linewidth=.6)+geom_point(size=2.2)+
  scale_colour_manual(values=ink)+scale_x_continuous(limits=c(0,5),breaks=0:5)+
  labs(title="Intermediate allele levels",subtitle="0.1 to <0.7 of the heterozygous expectation",
       x="Percent of windows with at least 200 reads") + common
response <- ggplot(libraries,aes(x=median_position,y=lib,colour=group))+
  geom_vline(xintercept=c(0,1),linetype=2,colour="#6e7880",linewidth=.35)+
  geom_segment(aes(x=q25,xend=q75,yend=lib),linewidth=.8)+geom_point(size=2.2)+
  scale_colour_manual(values=ink)+scale_x_continuous(breaks=seq(-1,2,.5))+
  labs(title="Held-out accessibility response",subtitle="Median and middle half of selected contrasts",
       x="Position between controls (0) and mutants (1)") + common

# 2. The lower panel uses a different reference and shows each of
# the six mutants. Reconstructing the historical *depth assignments*
# requires the missing strain VCFs. The relative levels are supplied.
strata$group <- ifelse(strata$lib==target,"target","other")
strata$depth <- factor(strata$stratum,levels=c("bottom25","25-75","75-95","top5"),
                       labels=c("Bottom 25%","25 to 75%","75 to 95%","Top 5%"))
write_precise(strata,file.path(out,"atac_plot_strata.tsv"))
profiles <- ggplot(strata,aes(x=depth,y=level_vs_het_capped20,group=lib,colour=group))+
  geom_hline(yintercept=1,linetype=2,colour="#6e7880",linewidth=.35)+
  geom_line(linewidth=.5,alpha=.75)+geom_point(size=2)+
  scale_colour_manual(values=ink)+scale_y_continuous(limits=c(0,1.2),breaks=seq(0,1.2,.2))+
  labs(title="Haplotype level in the six mutants by accessibility",
    subtitle="Retained chr8 sensitivity after excluding the insertion and capping each site at 20 observations",
    x="Depth in the other 11 libraries",y="ALT / expected ALT")+
  common+theme(axis.title.y=element_text(),panel.grid.major.x=element_blank())
result <- (genetics | response) / profiles +
  plot_layout(heights=c(1.16,1)) +
  plot_annotation(title="ATACmut1 has an intermediate genetic signal and a mutant-like accessibility profile",
    subtitle="The red point or line is ATACmut1. The lower panel uses the archived depth groups.",
    theme=theme(plot.title=element_text(size=14,face="bold"),plot.subtitle=element_text(size=10)))
ggsave(figure,result,width=10.5,height=7.6,device=grDevices::cairo_pdf)
print(subset(libraries,group=="target",select=c(lib,windows,percent,n_selected,median_position)))
cat("Saved",figure,"\n")
