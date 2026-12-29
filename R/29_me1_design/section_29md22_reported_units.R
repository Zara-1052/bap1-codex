# 29_me1_design/section_29md22_reported_units.R
# Would correcting the historical labels change any genotype call?
# Unit    a plotted RefSeq union and the reported nonmitochondrial denominator
# Inputs  29md07 mappings and tick test, 29c02 curated intervals and 29md05 labels
# Outputs 29_me1_design/tables/ denominator and unit effects, plus two corrected plots in figures/s5_units.pdf
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md22_reported_units.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_me1_design/tables"
figures <- "29_me1_design/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
volcano <- fread(file.path(out,"figure_B_ordered_points.tsv.gz"),dec=".")
marked <- fread(file.path(out,"figure_C_ordered_points.tsv.gz"),dec=".")
labels <- fread(file.path(out,"figure_s5_labels.tsv"))
gene <- fread("29_coding/tables/h3k27me1_intervals.tsv.gz",dec=".")[tested==TRUE]
axis <- fread(file.path(out,"figure_C_axis_check.tsv"))
stopifnot(any(labels$word=="(20519"),any(labels$word=="log10(H3K27me1"))

# 29md22.1  Retain every plotted symbol, correcting the denominator and unit ----
# Only the count of nonmitochondrial RefSeq intervals equals
# the caption's number. Some consist entirely of NR records.
i <- gene[volcano,on=c("chrom"="seqnames","start","end"),which=TRUE]
stopifnot(!anyNA(i),!anyDuplicated(i),length(i)==nrow(gene),all(volcano$matched),all(marked$matched))
volcano[,nr_only:=gene$nr_only[i]]
volcano[,selected:=FDR<=.05]
volcano[,mitochondrial:=seqnames=="chrM"]
subsets <- list(plotted=volcano,reported=volcano[mitochondrial==FALSE],only_NR=volcano[!mitochondrial & nr_only])
impact <- rbindlist(lapply(subsets,function(d) {
  up <- sum(d$selected & d$Fold>0)
  down <- sum(d$selected & d$Fold<0)
  data.table(rows=nrow(d),nr_only=sum(d$nr_only),gain=up,loss=down,gain_percent=100*up/nrow(d),
                     loss_percent=100*down/nrow(d))
}),idcol="denominator")
print(impact)
stopifnot(!any(volcano$selected & volcano$mitochondrial),nrow(marked)==sum(volcano$selected))
write_precise(impact,file.path(out,"s5_denominators.tsv"))
write_precise(volcano[mitochondrial==TRUE],file.path(out,"s5_mitochondrial.tsv"))

# 29md22.2  Relabel the measured log2 concentration without changing the numbers ----
# The 100 other purple marks in the MA panel are outside
# the matched subset. Show all and only the 802 identified
# highlights there. The diagnostic conversion is kept for
# comparison with the printed ticks, never as a replacement fit.
stopifnot(axis[axis=="Conc",rms]<axis[axis=="Conc_to_log10",rms])
marked[,converted_log10:=Conc*log10(2)]
write_precise(marked[,.(seqnames,start,end,Fold,FDR,Conc,converted_log10,j)],
              file.path(out,"s5_units.tsv"))
theme <- theme_minimal(base_size=11,base_family="DejaVu Sans")+
  theme(plot.title=element_text(face="bold",size=13),plot.title.position="plot",panel.grid.minor=element_blank(),
      panel.grid.major=element_line(colour="#DDE6EB",linewidth=.35),legend.position="none",plot.margin=margin(12,12,12,12))
a <- ggplot(volcano[order(selected)],aes(Fold,-log10(FDR),colour=selected))+
   geom_point(size=.82,alpha=.55,stroke=0)+scale_colour_manual(values=c("#536995","#B11D63"))+
   labs(title="A   All 20,526 plotted RefSeq intervals",x="log2(mutant / control)",y="−log10 FDR")+theme
b <- ggplot(marked,aes(Conc,Fold))+geom_hline(yintercept=0,colour="#536985")+
   geom_point(size=1.25,alpha=.66,colour="#B11D63",stroke=0)+
   labs(title="B   The 802 identified highlights",x="log2 mean normalized H3K27me1 count",y="log2(mutant / control)")+theme
chart <- (a+b)+plot_annotation(title="H3K27me1 in the v2 merged RefSeq intervals",
  subtitle="The 458 gains and 344 losses at FDR ≤ 0.05 are unchanged. Seven mitochondrial rows fall outside the reported total of 20,519.",
  caption="The right panel shows the matched significant subset of S5C. The coordinate scale is supported by both the group means and the printed ticks.",
  theme=theme(text=element_text(family="DejaVu Sans",colour="#183147"),
     plot.title=element_text(size=17,face="bold"),plot.caption=element_text(hjust=0),plot.margin=margin(16,18,14,18)))
ggsave(file.path(figures,"s5_units.pdf"),chart,width=13.7,height=6.4,device=cairo_pdf,bg="white")
cat("Saved corrections and their numerical consequences in",out,"and",figures,"\n")
