# 29_within_rna/section_29r13_local_figure.R
# What changes when we average gene contrasts or pool read densities?
# Unit    A mutant-minus-control contrast of high minus low positions.
# Inputs  29r05 primary RNA effects and 29r08 opposite-strand diagnostics.
# Outputs 29_within_rna/figures/local_rna.pdf and the two plot tables.
# From research/R in cleave run
# Rscript 29_within_rna/section_29r13_local_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
tables <- "29_within_rna/tables"
out <- "29_within_rna/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rna <- fread(file.path(tables,"within_rna_effects.tsv"),na.strings="NA")
sensitivity <- fread(file.path(tables,"within_rna_distribution.tsv"))
colors <- c("Libraries"="#156782","Chromosomes"="#B64D1C")

# 29r13.1  Put the two sources of uncertainty beside the same estimate ----
# Libraries estimate sampling uncertainty conditional on the chosen
# genomic weights. Whole-chromosome draws keep the measured libraries.
interval_rows <- function(d) {
  libraries <- d[,.(label,driver,measure,n_genes,n_blocks,estimate,low,high,unit="Libraries")]
  genome <- d[,.(label,driver,measure,n_genes,n_blocks,estimate,low=chr_low,high=chr_high,
                  unit="Chromosomes")]
  y <- rbind(libraries,genome)
  y[,unit:=factor(unit,levels=names(colors))]
  y[,label:=factor(label,levels=rev(d$label))]
  y
}
primary <- rna[minimum_bp==10000L & source=="sense"][order(driver,measure)]
primary[,label:=paste(ifelse(driver=="k36","H3K36me2","H3K27me1"),
   ifelse(measure=="meanlog","Mean log difference","Pooled log ratio"),sep="   ·   ")]
effect <- interval_rows(primary)
print(effect)
write_precise(effect,file.path(out,"sense_positions.tsv"))

# 29r13.2  Contrast detection with expectations at equal depth ----
# Detection is an event, in percentage points. The first expectation
# thins to minimum unsplit intronic pair depth. The last model applies
# a spatially constant opposite-strand rate separately to each library.
choices <- c(any="Observed detection",
             old_assigned_at_least_1="Equal depth, at least 1 pair",
             old_assigned_at_least_2="Equal depth, at least 2 pairs",
             constant_fraction="Uniform opposite-strand rate")
opposite <- sensitivity[driver=="k36" & exclude=="all" & source=="opposite"]
opposite <- opposite[match(names(choices),measure)]
stopifnot(identical(opposite$measure,names(choices)))
opposite[,label:=unname(choices[measure])]
detection <- interval_rows(opposite)
write_precise(detection,file.path(out,"opposite_detection.tsv"))

# 29r13.3  Keep the two measurement scales separate ----
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
   panel.grid.major.y=element_blank(),plot.title.position="plot",
   axis.title.y=element_blank(),axis.text=element_text(color="#253346"),
   legend.title=element_blank(),legend.position="bottom",
   plot.title=element_text(face="bold",size=13),
   plot.subtitle=element_text(color="#455062",size=10,margin=margin(b=7)),
   plot.margin=margin(8,15,8,10))
positions <- position_dodge(width=.51)
a <- ggplot(effect,aes(estimate,label,color=unit))+
  geom_vline(xintercept=0,linetype=2,color="grey50")+
  geom_errorbar(aes(xmin=low,xmax=high),width=.13,position=positions,linewidth=.8)+
  geom_point(size=2.5,position=positions)+scale_color_manual(values=colors)+
  labs(title="A   Sense RNA changes depend on how genes are combined",
       subtitle="1,439 genes selected by H3K36me2 and 1,421 by H3K27me1, each with at least 10 kb of intron on both sides",
       x="Relative RNA change on the higher side (log₂ units)")+style
b <- ggplot(detection,aes(estimate,label,color=unit))+
  geom_vline(xintercept=0,linetype=2,color="grey50")+
  geom_errorbar(aes(xmin=low,xmax=high),width=.13,position=positions,linewidth=.8)+
  geom_point(size=2.5,position=positions)+scale_color_manual(values=colors)+
  labs(title="B   Opposite-strand detection is sensitive to the required count",
       subtitle="H3K36me2 assignments only. The last row is a prediction under a uniform rate within each library.",
       x="Relative change in detection on the higher side (percentage points)")+style
figure <- (a/b)+plot_layout(guides="collect")+
  plot_annotation(title="Local nuclear RNA after Bap1 loss",
    subtitle="Higher and lower refer to the local histone response within a gene. Bars are 95% intervals.",
    theme=theme(plot.title=element_text(face="bold",size=17),plot.subtitle=element_text(size=11),
                plot.margin=margin(10,16,7,16)))
figure <- figure & theme(legend.position="bottom")
ggsave(file.path(out,"local_rna.pdf"),figure,width=10,height=7.5,device=cairo_pdf)
cat("Saved the two interval tables and local_rna.pdf in",out,"\n")
