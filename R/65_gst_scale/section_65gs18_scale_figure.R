# 65_gst_scale/section_65gs18_scale_figure.R
# How strongly do the gene-body and window conclusions depend on the GST scale?
# Unit    A pooled gene median or a count of fixed autosomal February windows.
# Inputs  Saved 65gs11b gene results and 65gs08 model counts.
# Outputs 65_gst_scale/tables/ scale_gene_plot.tsv, scale_window_plot.tsv
#         and 65_gst_scale/figures/reference_scale.pdf.
# From research/R in mariner_env or on the Mac with saved tables run
# Rscript 65_gst_scale/section_65gs18_scale_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("65_gst_scale/signal_grid.R")
figures <- Sys.getenv("GST_SCALE_FIGURES","65_gst_scale/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
genes <- read_scale("genebody_pooled_variants.tsv")
models <- read_scale("deseq_summary.tsv")
scales <- c("diffbind_full","aut_q15","share_q30u","outside","rle_peaks","percentile")
names <- c("Full library","Autosomal pairs","Unique pairs","Outside peaks","Median ratios","Percentile")

# 1. Keep the corrected final gene base in both versions. Only
# include genes whose mean is positive in both genotype groups.
# On the right, all six fits use the same fourteen libraries.
a <- genes %>% filter(endpoint=="restored",kind %in% c("rnorm","norm","share")) %>%
   mutate(measurement=factor(kind,levels=c("share","norm","rnorm"),
                             labels=c("Fragment share","RPKM","Percentile")),
          collection=ifelse(pool=="8v8_all_adult","All 16 adults","14 primary adults"))
b <- models %>% filter(set=="fall2025",design=="cond",scale %in% scales) %>%
   dplyr::select(scale,n_windows,up,down) %>% tidyr::pivot_longer(c(up,down),names_to="call",values_to="n") %>%
   mutate(measurement=factor(scale,levels=rev(scales),labels=rev(names)),
          signed=ifelse(call=="up",n,-n))
print(a)
print(b)
write_precise(a,file.path(scale_tables,"scale_gene_plot.tsv"))
write_precise(b,file.path(scale_tables,"scale_window_plot.tsv"))

# 2. A change in the median over genes and a change in individual
# calls have different denominators. Show the counts separately.
style <- theme_minimal(base_size=10)+theme(legend.position="top",legend.justification="left",
        panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        plot.title=element_text(face="bold",size=11),plot.subtitle=element_text(size=9.5))
left <- ggplot(a,aes(median,measurement,color=collection,group=collection))+
  geom_vline(xintercept=0,color="#A6AAB1")+
  geom_point(position=position_dodge(.36),size=2.7)+
  scale_color_manual(values=c("14 primary adults"="#934350","All 16 adults"="#17625C"))+
  scale_x_continuous(limits=c(-.35,.015),breaks=seq(-.3,0,.1))+
  labs(title="Median change across genes",subtitle="Pooled means per genotype, restored gene end",
       x="Median log2 mutant / control",y=NULL,color=NULL)+style
right <- ggplot(b,aes(signed,measurement,fill=call))+
  geom_col(width=.60)+geom_vline(xintercept=0,color="#55636E")+
  scale_fill_manual(values=c(down="#A0522C",up="#2C6094"),labels=c("Loss","Gain"))+
  scale_x_continuous(breaks=c(-2000,0,2000,4000,6000),labels=function(v) format(abs(v),big.mark=",",trim=TRUE))+
  labs(title="Significant fixed-window changes",subtitle="14 primary adults, FDR below 0.05",
       x="Number of windows",y=NULL,fill=NULL)+style
plot <- left+right+plot_layout(widths=c(1,1.23))+
    plot_annotation(title="Adult GST changes across normalization choices",
       caption="Gene medians exclude nonfinite ratios. All window models start from the same 199,515 autosomal regions.",
       theme=theme(plot.title=element_text(size=14,face="bold"),plot.caption=element_text(hjust=0)))
ggsave(file.path(figures,"reference_scale.pdf"),plot,device=cairo_pdf,width=10,height=4.35)
cat("Saved the plotting tables and",file.path(figures,"reference_scale.pdf"),"\n")
