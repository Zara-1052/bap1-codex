# 64_atac/section_64u_figures.R
# How can thousands of ATAC changes replicate while the gain excess depends on normalization?
# Unit    An autosomal full peak for testing and an animal for estimating offset uncertainty.
# Inputs  The 64h, 64i, 64j, 64l, 64n and 64t tables. No BAM needed to redraw.
# Outputs 64_atac/figures/{direction,unit}.pdf and the exact plotted data as TSV files.
# From research/R in cleave run   Rscript 64_atac/section_64u_figures.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "64_atac"
out <- file.path(folder,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
colors <- c(gain="#08796F",loss="#985136")
style <- theme_minimal(base_size=11)+theme(
  plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=10),
  axis.title.y=element_blank(),panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
  axis.text=element_text(colour="#393E44"),legend.position="bottom",legend.title=element_blank(),
  plot.margin=margin(8,12,8,8))
heading <- theme(plot.title=element_text(face="bold",size=16),
                 plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9))

# 1. Draw the seven scales for the same 74,435 peaks. Keep the
# adjusted model, the source BED edge and the arithmetic divisor
# fixed. The plotted percentages are of significant calls only.
fits <- read.delim(file.path(folder,"arithmetic/models/bed_full/de_summary.tsv"))
combined <- subset(fits,design=="~date+genotype")
labels <- c(diffbind_full_library="Full library",full_library_minus_chrM="Without chrM",
  autosomal_fragments="Autosomal fragments",reads_in_peaks="In peaks",
  RLE_peaks="Peak RLE",TMM_peaks="Peak TMM",TMM_bins10k="10 kb bin TMM")
combined$name <- unname(labels[combined$size_factors])
combined$percent <- 100*combined$up/combined$sig
combined$label <- sprintf("%.1f%%",combined$percent)
combined$direction <- ifelse(combined$percent>50,"gain","loss")
combined$name <- factor(combined$name,levels=rev(unname(labels)))
stopifnot(!anyNA(combined$name),all(combined$up+combined$down==combined$sig))
write_precise(combined,file.path(out,"balance.tsv"))
a <- ggplot(combined,aes(percent,name))+
  geom_vline(xintercept=50,linewidth=.4,colour="grey50",linetype="dashed")+
  geom_segment(aes(x=50,xend=percent,yend=name,colour=direction),linewidth=1.2)+
  geom_point(aes(colour=direction),size=3)+
  geom_text(aes(label=label,hjust=ifelse(percent>50,-.2,1.2)),size=3.2)+
  scale_colour_manual(values=colors,guide="none")+
  scale_x_continuous(limits=c(37,80),breaks=seq(40,80,10))+
  labs(title="A   Gains among significant calls",subtitle="All 12 libraries, adjusted for date",
       x="Peaks with higher accessibility in mutants (%)")+style

# 2. Select a peak on one collection date, estimate its direction
# in the other six animals and divide concordant signs by all calls.
# This differs from selecting on the pooled fit in the first panel.
held <- read.delim(file.path(folder,"changes/heldout.tsv"))
held <- subset(held,folder=="64_atac/arithmetic" & area=="replication_bed")
held$selected <- ifelse(held$called_in==250310,"March","July")
held$size <- ifelse(held$scale=="RLE_peaks","Peak RLE","Full library")
held$group <- factor(paste(held$size,held$selected,sep=" · "),
                     levels=rev(c("Full library · March","Full library · July","Peak RLE · March","Peak RLE · July")))
held$sign <- ifelse(held$direction=="up","gain","loss")
held$label <- sprintf("%.1f%%",held$pct_same_sign)
write_precise(held,file.path(out,"heldout.tsv"))
dodge <- position_dodge(width=.52)
b <- ggplot(held,aes(pct_same_sign,group,colour=sign,group=sign))+
  geom_point(position=dodge,size=3)+
  geom_text(aes(label=label),position=dodge,hjust=1.25,size=3.2,show.legend=FALSE)+
  scale_colour_manual(values=colors,labels=c(gain="Gain",loss="Loss"))+
  scale_x_continuous(limits=c(77,102),breaks=seq(80,100,5))+
  labs(title="B   Direction in held-out animals",subtitle="Grouped by scale and date of selection",
       x="Calls keeping their sign on the other date (%)")+style
direction <- (a+b)+plot_annotation(
  title="Individual ATAC changes replicate across collection dates",
  subtitle="The balance between gains and losses varies with the choice of library denominator.",
  caption="Adult cerebellum   /   Autosomal full peaks   /   Q15 outer fragments, BED coordinates   /   DESeq2 Wald tests, FDR < 0.05",
  theme=heading)
ggsave(file.path(out,"direction.pdf"),direction,width=11,height=5.4,bg="white",device=cairo_pdf)

# 3. Calibrate the size of the apparent count difference by width.
# Use the 747 sampled regions with finite offsets and lab Conc > 3.
# Each contributes one regional log2 difference in a width class.
width <- subset(read.delim(file.path(folder,"tables/width_offsets.tsv")),group!="all")
d <- rbind(data.frame(width=width$group,n=width$n,unit="Overlapping reads",offset=width$reads),
           data.frame(width=width$group,n=width$n,unit="Proper pairs",offset=width$fragments))
d$width <- factor(d$width,levels=width$group,labels=c("<150","150–299","300–599","600–1,199","≥1,200"))
write_precise(d,file.path(out,"width.tsv"))
bicolor <- c("Overlapping reads"="#08796F","Proper pairs"="#735691")
curve <- ggplot(d,aes(width,offset,colour=unit,group=unit))+
  geom_hline(yintercept=c(0,1),colour="grey70",linetype="dashed")+
  geom_line(linewidth=.65)+geom_point(size=2.4)+scale_colour_manual(values=bicolor)+
  labs(title="A   Expected concentration",subtitle="Median laboratory minus recomputed log2 signal",
       x="Reported peak width (bp)",y="Difference (log2)")+style+
  theme(axis.title.y=element_text(angle=90,margin=margin(r=9)),panel.grid.major.x=element_blank())

# 4. Show call totals for real read and pair counts, not doubled
# counts. This comparison uses all reported full-peak intervals.
x <- read.delim(file.path(folder,"read_models/reported/by_unit.tsv"))
m <- subset(x,regions=="all")
m$measure <- ifelse(m$counts=="reads","Overlapping reads","Assigned pairs")
m$name <- factor(m$libsize,levels=rev(c("idxstats_mapped","q15_all","q15_proper","as_run_guess")),
                 labels=rev(c("All mapped","All Q15","Proper Q15","By date")))
write_precise(m,file.path(out,"calls.tsv"))
totals <- ggplot(m,aes(sig,name,colour=measure))+
  geom_line(aes(group=name),orientation="y",colour="grey60",linewidth=.75)+
  geom_point(size=3)+
  geom_text(aes(label=format(sig,big.mark=","),hjust=ifelse(counts=="reads",-.25,1.25)),size=3.2)+
  scale_colour_manual(values=c("Overlapping reads"="#08796F","Assigned pairs"="#735691"))+
  scale_x_continuous(limits=c(10500,15000),breaks=c(11000,12000,13000,14000),
                     labels=function(v) format(v,big.mark=","))+
  labs(title="B   Discoveries under four library sizes",subtitle="All 75,867 full regions, including chrX and chrY",
       x="Significant regions (FDR < 0.05)")+style
unit <- (curve+totals)+plot_annotation(
  title="Read counts reproduce the laboratory concentration more closely",
  subtitle="Counting overlapping mates separately adds discoveries at every tested scale.",
  caption=paste("Realigned libraries and reported intervals. Panel A uses proper pairs with a Q15 end in the peak.",
    "Panel B allows other pairs with at least one Q15 mate.",sep="\n"),theme=heading)
ggsave(file.path(out,"unit.pdf"),unit,width=11.5,height=5.4,bg="white",device=cairo_pdf)
print(combined[c("name","up","down","label")])
cat("Saved the two ATAC comparisons and four figure tables in",out,"\n")
