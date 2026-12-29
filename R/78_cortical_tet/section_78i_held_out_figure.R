# 78_cortical_tet/section_78i_held_out_figure.R
# Where does a cortical or Bap1 5hmCG response recur at the same CpGs?
# Unit: the held-out mutant-minus-control difference in a lower-minus-upper fifth gradient.
# Inputs: 78g disjoint-chip and disjoint-pool contrasts.
# Outputs: 78_cortical_tet/{documented,historical}/transfer_plot.tsv and transfer.{pdf,png}
# Working directory: research/R
# Rscript 78_cortical_tet/section_78i_held_out_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("78_cortical_tet/array_inputs.R")
source("shared/precision.R")
experiments <- c("Hxd","KO","AK")
labels <- c("Tet1 HxD","Tet1 KO","Bap1 loss")
ink <- "#162D41"
versions <- c("documented","historical")

# 1. Each row selects the training probes from a different mutation.
# The columns test the selected gradient on a different set of mice.
# The two array tests share WT animals within their held-out half.
for (version in versions) {
  folder <- array_path(version)
  stats <- read.delim(file.path(folder,"array_heldout.tsv"))
  cells <- stats %>% filter(mark=="h",match=="controls") %>%
     mutate(x=match(assay,experiments),y=match(train_score,experiments),
            label=sprintf("%+.2f",effect),text=if_else(effect< -1.65,"white",ink))
  stopifnot(nrow(cells)==18L,!anyDuplicated(cells[c("test_fold","x","y")]),!anyNA(cells$x),!anyNA(cells$y))
  print(select(cells,test_fold,train_score,assay,effect,lower,upper))
  file <- file.path(folder,"transfer_plot.tsv")
  write_precise(cells,file)
  draw <- read.delim(file,colClasses=c(label="character"))
  stopifnot(identical(draw$label,sprintf("%+.2f",draw$effect)))

  # 2. Keep the common color limits and label every value.
  # A large negative diagonal means the original ordering recurs.
  # The two directions reuse the same animals, exchanging roles.
  panel <- function(fold) {
    x <- draw[draw$test_fold==fold, ]
    n <- unique(x$n_each)
    stopifnot(length(n)==1L)
    ggplot(x,aes(x,y))+
      geom_tile(aes(fill=effect))+
      scale_fill_gradientn(colours=rev(RColorBrewer::brewer.pal(9,"Blues")),limits=c(-3,.1),
                           oob=scales::squish,guide="none")+
      geom_text(aes(label=label,colour=text),size=4.4)+scale_colour_identity()+
      scale_y_reverse(breaks=1:3,labels=if (fold==0L) labels else NULL,expand=c(0,0))+
      scale_x_continuous(breaks=1:3,labels=labels,expand=c(0,0))+
      labs(title=sprintf("Test half %d   /   %s CpGs per fifth",fold+1L,format(n,big.mark=",")),
           x="Test experiment",y=if (fold==0L) "Training experiment" else NULL)+
      theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text=element_text(colour=ink),
         axis.text.y=element_text(margin=margin(r=8)),axis.title.x=element_text(margin=margin(t=6)),
         axis.title.y=element_text(margin=margin(r=6)),plot.title=element_text(size=11.3,face="bold",colour=ink),
         plot.margin=margin(11,12,10,10))
  }
  plot <- (panel(0L)+panel(1L))+plot_annotation(
    title="Where does a 5hmCG response recur at the same CpGs?",
    subtitle="Lower minus upper training fifth. Each cell shows the held-out genotype contrast in percentage points.",
    caption=paste("Negative values indicate recurrence. Tet1 uses adult cortex and Bap1 uses adult cerebellum.",
             "Halves exchange roles. Tet1 KO and WT use different chips. Intervals are in the plotted table.",sep="\n"),
    theme=theme(plot.title=element_text(size=16,face="bold",colour=ink),
          plot.subtitle=element_text(size=10.6,colour="#476073"),
          plot.caption=element_text(hjust=0,size=10,colour=ink),plot.margin=margin(14,18,14,18)))
  ggsave(file.path(folder,"transfer.pdf"),plot,width=9.9,height=5.15,device=cairo_pdf)
  ggsave(file.path(folder,"transfer.png"),plot,width=9.9,height=5.15,dpi=160)
  cat("Saved",version,"figure and plotted estimates under",folder,"\n")
}
