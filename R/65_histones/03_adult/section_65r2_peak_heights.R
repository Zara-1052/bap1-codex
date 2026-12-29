# 65_histones/03_adult/section_65r2_peak_heights.R
# What does a tied SEACR maximum look like, and how well do the
# candidate fragment classes explain the different files?
# Unit    One base at a RING1B peak, or one adult laboratory peak file.
# Inputs  65n4 tied bases, 65p2 whole-chromosome tests, 65r date summaries.
# Outputs 65_histones/03_adult/figures/{tied_height,fragment_class}.pdf,
#         fragment_rates.tsv and relative_shift.tsv.
# From research/R in cleave run
# Rscript 65_histones/03_adult/section_65r2_peak_heights.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "65_histones/03_adult/tables"
out <- "65_histones/03_adult/figures"
dir.create(out,showWarnings=FALSE)
profile <- read.delim(file.path(folder,"tied_bases.tsv"))
measurements <- read.delim(file.path(folder,"variants_chr11_19.tsv"))
libraries <- read.delim(file.path(folder,"date_shift.tsv"))
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=12),axis.text=element_text(colour="#35484B"),
  legend.position="bottom",strip.text=element_text(face="bold"))
headings <- theme(plot.title=element_text(face="bold",size=15),
  plot.caption=element_text(hjust=0,size=9),plot.margin=margin(12,16,10,12))

# 1. The outermost maximal bases bracket a lower stretch. Zoom in
# on the reported interval so that a single tied call can be checked.
left <- min(profile$relative[profile$reported])
right <- max(profile$relative[profile$reported])+1L
closer <- subset(profile,relative>=left-35 & relative<=right+35)
title <- sprintf("RING1B mut3, mm10 %s [%d, %d)",profile$chrom[1],
                 min(profile$position),max(profile$position)+1L)
peak <- ggplot(closer,aes(relative,depth))+
  annotate("rect",xmin=left,xmax=right,ymin=-Inf,ymax=Inf,fill="#CEE6E2",alpha=.72)+
  geom_step(colour="#194A59",linewidth=.85)+
  geom_point(data=subset(closer,maximum),colour="#B34E25",size=1.9)+
  scale_y_continuous(breaks=seq(0,22,2))+
  labs(title="A maximum can occur in separated runs",subtitle=title,
    x="Base offset from peak start (bp)",y="Overlapping fragments",
    caption=sprintf("Shading marks SEACR column 6 at offsets [%d, %d). Orange points show bases with %d fragments.\nThe first and last maxima define the reported span. Bases between them can have lower coverage.",
                    left,right,max(profile$depth)))+style+headings
ggsave(file.path(out,"tied_height.pdf"),peak,width=8.2,height=4.7,bg="white",device=cairo_pdf)

# 2. Compare the fraction of exact maximum heights on the same two
# chromosomes. Each mark-file pair is one point, irrespective of width.
m <- measurements
m$rule <- factor(m$variant,c("lt120_dedup","lt120_dup","all_dedup","q30","all_dup"),
  c("<120 bp, collapsed","<120 bp, repeats kept","All lengths, collapsed","All lengths, Q30","All lengths, repeats kept"))
m$percent <- 100*m$c5_exact/m$c5_n
m$rate <- 100*m$c5_within10/m$c5_n
write_precise(m,file.path(out,"fragment_rates.tsv"))
palette <- c(H2AK119ub="#765694",H3K27ac="#B6552A",H3K27me3="#196662")
rates <- ggplot(m,aes(percent,rule,colour=mark))+
  geom_point(size=2.3,alpha=.78,position=position_jitter(width=0,height=.13,seed=5))+
  scale_colour_manual(values=palette,guide="none")+
  scale_x_continuous(limits=c(0,100),breaks=seq(0,100,20))+
  labs(title="A    Exact height matches on chromosomes 11 and 19",
    x="Peaks matching the recorded height (%)",y=NULL,colour=NULL)+style

# 3. Compare alignment and pileup differences on a common percent
# scale. Each point is a library. The dashed line denotes equality.
d <- libraries
d$excess <- 100*(d$proper_ratio-1)
d$mean_shift <- 100*d$mean_rel_diff_all
d$collection <- ifelse(d$date=="2025-04-01","1 Apr 2025",ifelse(d$date=="2025-05-14","14 May 2025","Earlier"))
write_precise(d,file.path(out,"relative_shift.tsv"))
shift <- ggplot(d,aes(excess,mean_shift,colour=mark,shape=collection))+
  geom_abline(intercept=0,slope=1,colour="grey50",linetype=2)+geom_point(size=3,alpha=.9)+
  scale_colour_manual(values=palette)+
  scale_shape_manual(values=c(Earlier=16,"1 Apr 2025"=17,"14 May 2025"=15))+
  labs(title="B    The small height bias tracks the number of concordant pairs",
      x="Realigned proper pairs relative to lab concordant pairs (% difference)",
      y="Mean height\ndifference (%)",colour=NULL,shape="Collection")+style
figure <- (rates/shift)+plot_layout(guides="collect")+plot_annotation(
  title="Which fragments explain the laboratory peak files?",
  subtitle="One point per file for 30 adult libraries. The same laboratory peaks are evaluated under each counting rule.",
  caption="Collapsed counts keep one fragment per pair of endpoints. Q30 requires both mates at MAPQ 30 or higher.\nPanel B uses all autosomes and unfiltered fragments. The mean is relative to SEACR column 5.",
  theme=headings)
figure <- figure & theme(legend.position="bottom")
ggsave(file.path(out,"fragment_class.pdf"),figure,width=10.6,height=8.2,bg="white",device=cairo_pdf)
cat("Saved one peak and the complete library comparison in",out,"\n")
