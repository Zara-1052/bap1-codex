# 67_snp_blocks/section_67p11_rna_figure.R
# Which gene bodies enter the RNA test when the proposed chr8 boundary moves from 49 to 47.5 Mb?
# Unit    A tested adult RNA gene or an interval-level odds ratio.
# Inputs  Retained 10d membership and four boundary alternatives from 67p10.
# Outputs 67_snp_blocks/figures/rna_boundary.pdf and regional/{boundary_plot_genes,
#         boundary_plot_odds,overlapping_hits}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67p11_rna_figure.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
out <- "67_snp_blocks/regional"
figure <- "67_snp_blocks/figures/rna_boundary.pdf"
assigned <- read.delim(file.path(out,"adult_local_genes.tsv"))
test <- read.delim(file.path(out,"adult_boundary_tests.tsv"))
data.table::setDTthreads(1L)

# 1. The tables are in zero-based BED coordinates. A gene's midpoint
# can be above 47.5 Mb even if some of its bases lie below that line.
# Draw the eight genes that join the tested set, retaining both ends.
genes <- subset(assigned,model=="retained" & minority_core_midpoint & !initial_core_midpoint)
genes <- genes[order(genes$start),]
genes$label <- factor(genes$gene_symbol,levels=rev(genes$gene_symbol))
genes$call <- ifelse(!genes$positive,"Other tested genes",
               ifelse(genes$log2FoldChange>0,"Higher in mutant","Lower in mutant"))
write_precise(genes,file.path(out,"boundary_plot_genes.tsv"))
print(genes[c("gene_symbol","start","end","mid","call")])

# 2. Test counts need not correspond to independent loci. Group
# overlapping positive spans without regard to strand. Keep this
# descriptive count separate from the original gene-based tests.
hits <- subset(assigned,model=="retained" & minority_core_midpoint & positive)
hits <- hits[order(hits$start),]
prior_end <- c(-Inf,head(cummax(hits$end),-1L))
hits$region <- cumsum(hits$start>=prior_end)
hits$overlapping_hits <- as.integer(table(hits$region)[as.character(hits$region)])
print(subset(hits,overlapping_hits>1L,select=c(gene_symbol,start,end,strand,region)))
cat(nrow(hits),"DE records in",max(hits$region),"nonoverlapping groups\n")
write_precise(hits,file.path(out,"overlapping_hits.tsv"))

# 3. Each midpoint comparison has its own exact conditional interval.
# Show the fully contained alternative separately. The four-choice
# Holm sensitivity in 67p10 is calculated for each assignment rule.
interval <- subset(test,model=="retained" & background=="genome" &
   (assignment=="midpoint" | (assignment=="contained" & rule=="minority_core")))
labels <- c(initial_core="49–69 Mb",minority_core="47.5–69 Mb",extended_test="44–69 Mb",review_flag="30–72 Mb")
interval$title <- paste(labels[interval$rule],ifelse(interval$assignment=="midpoint","midpoint","fully contained"))
interval <- interval[c(1,2,5,3,4),]
interval$label <- factor(interval$title,levels=rev(interval$title))
interval$counts <- sprintf("%d / %d",interval$hits,interval$inside)
write_precise(interval,file.path(out,"boundary_plot_odds.tsv"))
print(interval[c("label","counts","lo","hi","p","holm_four")])

theme_boundary <- theme_minimal(base_size=11)+
  theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),axis.title.y=element_blank(),
        plot.title=element_text(size=12,face="bold"),plot.subtitle=element_text(size=10),
        legend.position="top",legend.title=element_blank())
left_edge <- ggplot(genes,aes(x=mid/1e6,y=label,colour=call))+
  geom_vline(xintercept=c(47.5,49),colour="#495868",linetype=2,linewidth=.45)+
  geom_segment(aes(x=start/1e6,xend=end/1e6,yend=label),linewidth=1.4)+geom_point(size=2.5)+
  scale_colour_manual(values=c("Higher in mutant"="#176b68","Lower in mutant"="#b0432f",
                               "Other tested genes"="#738197"))+
  scale_x_continuous(limits=c(47.4,49.05),breaks=seq(47.5,49,.25))+
  labs(title="Eight genes enter when the left edge moves by 1.5 Mb",
       subtitle="Dots show midpoints. Trappc11 crosses the proposed edge at 47.5 Mb.",
       x="Chromosome 8 position (Mb)") + theme_boundary
odds <- ggplot(interval,aes(x=odds,y=label))+
  geom_vline(xintercept=1,colour="#495868",linetype=2,linewidth=.45)+
  geom_segment(aes(x=lo,xend=hi,yend=label),linewidth=.75,colour="#355c76")+
  geom_point(size=2.7,colour="#16374f")+
  geom_text(aes(x=3.92,label=counts),hjust=1,size=3.4)+
  scale_x_continuous(breaks=seq(.5,3.5,.5),limits=c(.45,4))+
  labs(title="A broader interval does not consistently enrich for differential RNA",
       subtitle="Lines show 95% conditional intervals. Counts at right are differential / tested genes.",
       x="Odds ratio for differential RNA inside versus outside the interval") + theme_boundary
result <- left_edge / odds + plot_layout(heights=c(1.35,1))+
  plot_annotation(title="Adult RNA enrichment depends on the chr8 boundary",
    caption="Exploratory comparison. No midpoint result passes Holm adjustment over the four intervals.",
    theme=theme(plot.title=element_text(size=15,face="bold"),plot.caption=element_text(size=10,hjust=0)))
ggsave(figure,result,width=9.3,height=7.4,device=grDevices::cairo_pdf)
cat("Saved",figure,"\n")
