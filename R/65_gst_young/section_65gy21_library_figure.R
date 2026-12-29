# 65_gst_young/section_65gy21_library_figure.R
# Are GST gains at adult-selected sites visible in individual early pools?
# Unit    One pooled library or a within-collection mutant–control contrast.
# Inputs  65gy13 peak shares and effect estimates, 65ga02 library key.
# Outputs 65_gst_young/tables/ library_points.tsv, library_intervals.tsv
#         and 65_gst_young/figures/age_shares.pdf.
# From research/R in mariner_env or on the Mac with saved inputs run
# Rscript 65_gst_young/section_65gy21_library_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("65_gst_runs/input_tables.R")
directory <- Sys.getenv("GST_YOUNG_FIGURES","65_gst_young/figures")
dir.create(directory,recursive=TRUE,showWarnings=FALSE)
lib <- read_gst("library_size.tsv")
shares <- read_gst("peak_shares.rds",young_tables)$lab_up$total
estimates <- read_gst("effects_aggregate.tsv",young_tables)
stopifnot(identical(colnames(shares),lib$track))
groups <- c("P12","P13","a250724","a250917","a260404")
labels <- c("P12\nApr 26","P13\nFeb 26","P90\nJul 25","Adult\nSep 25","Adult\nApr 26")
colors <- c(ctrl="#206C76",mut="#AE4A2A")

# 1. Small offsets separate replicates without changing their
# height. Each point represents one library, never a genomic peak.
points <- lib %>% transmute(track,group,genotype,replicate,log2_share=shares["lib",]) %>%
  group_by(group,genotype) %>% mutate(x=match(group,groups)+ifelse(genotype=="ctrl",-.16,.16)+
        .045*(row_number()-(n()+1)/2)) %>% ungroup()
controls <- points %>% group_by(group,genotype) %>% summarise(n=n(),mean=mean(log2_share),.groups="drop")
print(controls)
write_precise(points,file.path(young_tables,"library_points.tsv"))

# 2. Display the biological replicate intervals separately from the
# genomic intervals. April adult contributes one pair and an estimate
# without a biological replicate interval.
intervals <- estimates %>% filter(site_set=="lab_up",run %in% groups,scale=="lib") %>%
  mutate(x=match(run,groups),available=!is.na(rep_lo)) %>% arrange(x)
print(intervals[,c("run","effect","rep_lo","rep_hi")])
write_precise(intervals,file.path(young_tables,"library_intervals.tsv"))
style <- theme_minimal(base_size=10)+theme(panel.grid.major.x=element_blank(),
    panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=11),
    axis.text.x=element_text(color="#23303B"),legend.position="top")
scale_runs <- scale_x_continuous(breaks=seq_along(groups),labels=labels,limits=c(.55,5.45))
raw <- ggplot(points,aes(x,log2_share,color=genotype))+
  geom_point(size=2.6)+scale_color_manual(values=colors,labels=c("Control","Mutant"))+
  scale_runs+labs(x=NULL,y="log2 share of autosomal fragments",color=NULL,
                 title="Signal in each library")+style
effects <- ggplot(intervals,aes(x,effect))+
  geom_hline(yintercept=0,color="#89949E",linetype="dashed")+
  geom_errorbar(data=filter(intervals,available),aes(ymin=rep_lo,ymax=rep_hi),width=.12,color="#344A60")+
  geom_point(aes(shape=available),color="#344A60",size=2.8)+
  scale_shape_manual(values=c("TRUE"=16,"FALSE"=1),labels=c("One per genotype","Replicated"))+
  scale_runs+labs(x=NULL,y="Mutant minus control (log2)",shape=NULL,
                 title="Genotype effects with 95% Welch intervals")+style
figure <- raw+effects+plot_annotation(
  title=sprintf("GST signal at %s peaks called higher in adult mutants",
                format(unique(intervals$n_sites),big.mark=",")),
  caption="July and September adults selected the peaks. The April adult pair and both early collections were held out.",
  theme=theme(plot.title=element_text(size=14,face="bold"),plot.caption=element_text(hjust=0)))
ggsave(file.path(directory,"age_shares.pdf"),figure,device=cairo_pdf,width=10,height=4.6)
cat("Saved plotting tables and",file.path(directory,"age_shares.pdf"),"\n")
