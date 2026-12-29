# 65_histones/02_crossmark/section_65m3_compare_references.R
# Does the apparent gain persist across dates and different denominators?
# Unit    One collection date, peak count per fit or library in a PCA.
# Inputs  65j4 filtered DESeq2 results, 65k shares and 65l PCA tables.
# Outputs 65_histones/02_crossmark/figures/{references,selection}.pdf
#         and dates.tsv, discoveries.tsv, selection.tsv.
# From research/R in cleave run
# Rscript 65_histones/02_crossmark/section_65m3_compare_references.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "65_histones/02_crossmark/tables"
out <- "65_histones/02_crossmark/figures"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
daily <- subset(read.delim(file.path(folder,"excess_by_date.tsv")),mapq=="q15")
labels <- c(H3K27ac="H3K27ac in H3K27me3 peaks",H3K27me3="H3K27me3 in H3K27ac peaks")
palette <- c("Target peaks"="#125762","Local flanks"="#BC6337","Remote"="#765694")
common <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
  strip.text=element_text(size=11,face="bold"),legend.position="bottom",
  plot.title=element_text(face="bold",size=12),axis.text=element_text(colour="#33454F"))
headings <- theme(plot.title=element_text(face="bold",size=16),
  plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9),
  plot.margin=margin(12,16,12,14))

# 1. Each date is shown separately because pooling hides the small
# January H3K27ac change. Bars and ratios are on different scales.
daily$panel <- unname(labels[daily$mark])
dates <- rbind(data.frame(daily,region="Target peaks",log_ratio=daily$target),
               data.frame(daily,region="Local flanks",log_ratio=daily$flank),
               data.frame(daily,region="Remote",log_ratio=daily$remote))
dates$region <- factor(dates$region,names(palette))
write_precise(dates,file.path(out,"dates.tsv"))
changes <- ggplot(dates,aes(date,log_ratio,colour=region,shape=region))+
  geom_hline(yintercept=0,linewidth=.4,colour="grey45")+
  geom_point(size=3.5,position=position_dodge(width=.55))+
  facet_wrap(~panel,scales="free_x")+scale_colour_manual(values=palette)+
  labs(title="A    Fraction of the library by collection date",x=NULL,
       y="log2(mutant / control)",colour=NULL,shape=NULL)+common

# 2. Show the complete set of filtered Q15 calls from the review
# with the same genotype-only design. The local reference asks
# whether a peak rises relative to its 5–20 kb neighbourhood.
load_counts <- function(key) {
  path <- file.path(folder,"models","lab_q15",key,"specificity_filtered.tsv")
  d <- subset(read.delim(path),design=="g")
  d$panel <- unname(labels[ifelse(d$panel=="4H","H3K27ac","H3K27me3")])
  d
}
ac <- load_counts("K27ac_inK27me3")
me3 <- load_counts("K27me3_inK27ac")
calls <- rbind(ac,me3)
bars <- rbind(data.frame(calls,direction="Gains",sites=calls$up),
              data.frame(calls,direction="Losses",sites=calls$down))
bars$denominator <- factor(bars$reference,c("depth","closure","flank","remote"),
                           c("All pairs","Outside own","Local flanks","Remote"))
bars$label <- format(bars$sites,big.mark=",",trim=TRUE)
write_precise(bars,file.path(out,"discoveries.tsv"))
dodge <- position_dodge(width=.75)
discoveries <- ggplot(bars,aes(denominator,sites,fill=direction))+
  geom_col(width=.68,position=dodge)+
  geom_text(aes(label=label),position=dodge,vjust=-.5,size=3.2)+
  facet_wrap(~panel,scales="free_y")+scale_y_continuous(expand=expansion(mult=c(0,.15)))+
  scale_fill_manual(values=c(Gains="#125762",Losses="#BC6337"))+
  labs(title="B    Significant peaks by normalization reference",x=NULL,
       y="Peaks at FDR < 0.05",fill=NULL)+common+theme(panel.grid.major.x=element_blank())
figure <- (changes/discoveries)+plot_annotation(
    title="Adult H3K27 changes depend on the reference",
    subtitle="Autosomal fragments with both mates at MAPQ 15 or higher. Peak sets come from single 2022 controls.",
    caption=paste0("A uses midpoint fractions in 100 bp cells. Points summarize libraries within each collection date.\n",
        "B uses full-span overlaps, the reported start, geometric size factors and DESeq2 without a date term.\n",
        "Outside own counts midpoints beyond the assayed mark’s control peaks. The two y scales in B differ."),
    theme=headings)
ggsave(file.path(out,"references.pdf"),figure,width=11,height=8.8,device=cairo_pdf,bg="white")

# 3. Compare PCA of all tested rows with a PCA restricted by lab FDR.
# Shape reports collection date and colour reports genotype.
scores <- subset(read.delim(file.path(folder,"pca_scores.tsv")),coordinate=="lab" & method=="floor")
variance <- subset(read.delim(file.path(folder,"pca_summary.tsv")),coordinate=="lab" & method=="floor")
key <- c("analysis","subset")
for (pc in 1:2) {
  one <- variance[variance$pc==pc,c(key,"var_explained")]
  names(one)[3] <- paste0("variance",pc)
  scores <- merge(scores,one,by=key,all.x=TRUE)
}
scores$group <- factor(scores$genotype,c("ctrl","mut"),c("Control","Mutant"))
write_precise(scores,file.path(out,"selection.tsv"))
panel <- function(name,subset_name) {
  d <- scores[scores$analysis==name & scores$subset==subset_name,]
  mark <- if (name=="K27ac_inK27me3") "H3K27ac" else "H3K27me3"
  set <- if (subset_name=="all_tested") "All tests" else "Lab FDR ≤ 0.05"
  ggplot(d,aes(PC1,PC2,shape=date,colour=group))+
    geom_hline(yintercept=0,colour="grey75",linewidth=.3)+
    geom_vline(xintercept=0,colour="grey75",linewidth=.3)+geom_point(size=3.3,show.legend=TRUE)+
    scale_colour_manual(values=c(Control="#326D9A",Mutant="#B14F33"))+
    scale_shape_manual(values=c("2024-01-03"=16,"2024-07-25"=17,"2024-08-12"=15,"2025-04-01"=18),
                       limits=sort(unique(scores$date)),drop=FALSE)+
    guides(shape=guide_legend(order=2,override.aes=list(colour="#36444D",shape=c(16,17,15,18))),
           colour=guide_legend(order=1,override.aes=list(shape=16)))+
    labs(title=paste(labels[mark],set,sep="   /   "),colour=NULL,shape="Collection",
         x=sprintf("PC1 (%.1f%%)",100*d$variance1[1]),y=sprintf("PC2 (%.1f%%)",100*d$variance2[1]))+
    common+theme(plot.title=element_text(size=10.6))
}
acetyl <- panel("K27ac_inK27me3","all_tested")+panel("K27ac_inK27me3","lab_FDR05_only")
methyl <- panel("K27me3_inK27ac","all_tested")+panel("K27me3_inK27ac","lab_FDR05_only")
pca <- (acetyl/methyl)+plot_layout(guides="collect")+plot_annotation(
   title="Selecting peaks changes the principal axes",
   subtitle="The same libraries appear on both sides. The right column uses genotype-dependent selection.",
   caption="Q15 fragment counts normalized by depth, floored at one and log2 transformed. Each peak was centered across libraries.",
   theme=headings)
pca <- pca & theme(legend.position="bottom")
ggsave(file.path(out,"selection.pdf"),pca,width=11,height=8.2,device=cairo_pdf,bg="white")
cat("Saved both comparisons and three underlying tables in",out,"\n")
