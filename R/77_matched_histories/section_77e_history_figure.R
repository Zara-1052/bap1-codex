# 77_matched_histories/section_77e_history_figure.R
# Does the developmental ordering depend on the tissue and the perturbation?
# Unit: late minus early for the center-minus-flank 5hmCG genotype effect.
# Inputs: 77d Q20 history differences, separate WT estimates and four lab pairs.
# Outputs: 77_matched_histories/tables/history_{plot,points}.tsv and figures/history.{pdf,png}
# Working directory: research/R
# Rscript 77_matched_histories/section_77e_history_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "77_matched_histories"
out <- file.path(folder,"figures")
tables <- file.path(folder,"tables")
dir.create(out,showWarnings=FALSE)
data <- read.delim(file.path(tables,"history_primary_effects.tsv"))
guide <- data.frame(other=c("pc_early","frank_early","gc_early"),
          definition=c("Purkinje ATAC / P0 to P56","Frank H3K27ac / P7 to P60","Granule H3K27ac / P10 to P20"),
          position=0:2)
ink <- "#162D41"

# 1. Use complete R1 observations with Q20. Chromosome intervals
# describe sensitivity to genomic position at fixed library identity.
selected <- data %>% filter(mode=="r1",mark=="h") %>%
    inner_join(guide,by="other",relationship="many-to-one")
means <- selected %>% filter(source %in% c("pc_vs_mean","lab")) %>%
    mutate(annotation=sprintf("%+.2f",difference),text_x=hi+.26)
print(means[c("source","late","other","strata","difference","lo","hi")])
write_precise(means,file.path(tables,"history_plot.tsv"))

# 2. The two WT estimates share the TKO sample. Put these below
# its mean at the same height. In the lab use separate heights for
# all four within-sex and within-batch pair effects.
controls <- selected %>% filter(source %in% c("pc_vs_WT1","pc_vs_WT2")) %>%
        transmute(point=source,source="pc_vs_mean",other,observed=difference,y=position+.24)
laboratory <- means %>% filter(source=="lab") %>%
     tidyr::pivot_longer(paste0("pair",0:3),names_to="point",values_to="observed") %>%
     transmute(source,other,point,observed,y=position+.17+.065*as.integer(sub("pair","",point)))
extras <- bind_rows(controls,laboratory)
stopifnot(nrow(means)==6L,nrow(extras)==18L)
write_precise(extras,file.path(tables,"history_points.tsv"))

# 3. The horizontal scale is common to both panels. The adult
# genotypes and tissue compositions are different in the two studies.
summary <- read.delim(file.path(tables,"history_plot.tsv"),colClasses=c(annotation="character"))
examples <- read.delim(file.path(tables,"history_points.tsv"))
panel <- function(study,title,colour,left=FALSE) {
  d <- summary[summary$source==study, ]
  x <- examples[examples$source==study, ]
  labels <- if (left) sub(" / ","\n",d$definition,fixed=TRUE) else NULL
  ggplot(d)+geom_vline(xintercept=0,colour="#7F919C",linewidth=.4,linetype="dashed")+
    geom_hline(yintercept=c(.57,1.57),colour="#D7DFE6",linewidth=.4)+
    geom_segment(aes(x=lo,xend=hi,y=position,yend=position),colour=colour,linewidth=.85)+
    geom_point(aes(difference,position),colour=colour,size=3.1)+
    geom_text(aes(x=text_x,y=position,label=annotation),size=3.35,hjust=0,colour=colour)+
    geom_point(data=x,aes(observed,y,shape=point),colour=colour,alpha=.7,size=if (left) 2.6 else 1.95)+
    scale_shape_manual(values=c(pc_vs_WT1=17,pc_vs_WT2=15,pair0=16,pair1=16,pair2=16,pair3=16),guide="none")+
    scale_x_continuous(breaks=seq(-4,6,2))+
    scale_y_reverse(breaks=d$position,labels=labels)+
    coord_cartesian(xlim=c(-5,6.7),ylim=c(-.47,2.55),expand=FALSE)+
    labs(x="Difference (percentage points)",y=NULL,title=title)+
    theme_classic(base_size=11)+
    theme(axis.line.y=element_blank(),axis.line.x=element_line(linewidth=.35,colour="#75808A"),
           axis.ticks.y=element_blank(),axis.text.y=element_text(margin=margin(r=7),size=10,colour=ink),
           plot.title=element_text(colour=ink,face="bold",size=12),plot.margin=margin(10,12,9,9))
}
a <- panel("pc_vs_mean","A    Tet triple KO, Purkinje cells","#225D8D",TRUE)
b <- panel("lab","B    Bap1 mutant, cerebellum","#AA492A")
figure <- (a+b)+plot_annotation(
    title="Where does the spatial 5hmCG response distinguish late from early sites?",
    subtitle="Late minus early for the center-versus-flank genotype effect after matching P7 modification and CpG density",
    caption=paste("Bars show 95% chromosome intervals. Triangles and squares compare the same TKO with WT1 and WT2, respectively.",
             "One TKO assay pair, R1 at Q20. Small Bap1 dots show four differences within sex and batch.",sep="\n"),
    theme=theme(plot.title=element_text(face="bold",size=16,colour=ink),plot.subtitle=element_text(size=11,colour="#476073"),
                plot.caption=element_text(hjust=0,colour=ink,size=10),plot.margin=margin(13,17,14,17)))
ggsave(file.path(out,"history.pdf"),figure,width=11.6,height=5.5,device=cairo_pdf)
ggsave(file.path(out,"history.png"),figure,width=11.6,height=5.5,dpi=160)
cat("Saved history figure under",out,"\n")
