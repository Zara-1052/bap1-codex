# 68_tissues/section_68nt11_tissue_figure.R
# Which assay shows a negative TET slope when tissue trajectories disagree?
# Unit: a 5hmCG slope per score SD, on the same CpGs for each row.
# Inputs: 68nt07 tissue coefficients, omissions and coverage.
# Outputs: figures/tissues.{pdf,png}, tissue_figure.tsv and tissue_positions.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt11_tissue_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(dplyr)})
source("shared/precision.R")
tables <- "68_tissues/tables"
figures <- "68_tissues/figures"
dir.create(figures,showWarnings=FALSE)
results <- data.table::fread(file.path(tables,"cortex.tsv.gz"),data.table=FALSE)
support <- read.delim(file.path(tables,"cortex_support.tsv"))
cases <- data.frame(group=c("Li_loss_Cb_stable","Li_stable_Cb_loss","Li_loss_Cb_loss",
    "Li_loss_lt40","Li_loss_40to60","Li_loss_ge60"),center=c(5.96,4.93,3.9,2.07,1.03,0),
    title=c("Cortex loss, cerebellum stable","Cortex stable, cerebellum loss","Loss in both tissues",
            "Less than 40% modified","40% to below 60%","At least 60% modified"))
ink <- "#183249"
palette <- c(ACE_H="#6754A6",nanopore_H="#007970")
samples <- c(ACE_H="Cortical neurons, ACE-seq",nanopore_H="Whole cerebellum, nanopore")

# 1. The first three rows cross the tissue labels. The remaining
# rows refer to all cortical losses, grouped by the P39 endpoint.
# Each interval uses all 19 paired chromosome omissions.
n <- support %>% filter(version=="neuron",kind=="strand") %>%
   group_by(group) %>% summarise(min=min(dyads),max=max(dyads),.groups="drop")
data <- results %>% filter(version=="neuron",estimate=="common_TM",group %in% cases$group,
                   measure %in% names(samples)) %>% left_join(n,by="group",relationship="many-to-one")
stopifnot(nrow(data)==24L,!anyNA(data),!anyDuplicated(data[c("group","kind","measure")]))
write_precise(data,file.path(figures,"tissue_figure.tsv"))
points <- data %>% left_join(cases,by="group",relationship="many-to-one") %>%
  mutate(y=center+ifelse(measure=="ACE_H",.18,-.18),signed=sprintf("%+.2f",value),
         label_x=hi+.033*ifelse(kind=="dyad",3.7+4.05,7.13+2.1))
labels <- cases %>% left_join(filter(n,group %in% cases$group),by="group",relationship="one-to-one") %>%
  mutate(sites=ifelse(min==max,format(min,big.mark=",",trim=TRUE),
                paste0(format(min,big.mark=",",trim=TRUE),"–",format(max,big.mark=",",trim=TRUE))),
                printed=paste0(title,"\n",sites," CpGs"))
print(points %>% filter(group=="Li_loss_Cb_stable") %>% select(kind,measure,value,lo,hi,min,max))
write_precise(points,file.path(figures,"tissue_positions.tsv"))
write_precise(labels,file.path(figures,"tissue_labels.tsv"))

# 2. Keep the two score scales distinct. The horizontal axis is in
# percentage points per reference SD of TET substrate preference.
plot_effects <- function(kind) {
  separate <- kind=="dyad"
  part <- points[points$kind==kind,]
  limits <- if (separate) c(-4.05,3.7) else c(-2.1,7.13)
  title <- if (separate) "A    Different CpGs in a 500 bp tile" else "B    Opposite strands at one CpG"
  plot <- ggplot(part,aes(value,y,colour=measure))+
    geom_hline(yintercept=c(5.44,4.42,1.56,.525),colour="#DEE7EE",linewidth=.3)+
    geom_hline(yintercept=3.36,colour="#B7C7D5",linewidth=.55)+
    geom_vline(xintercept=0,colour="#8DA2B1",linewidth=.4)+
    geom_segment(aes(x=0,xend=value,yend=y),linewidth=2.7,alpha=.16,show.legend=FALSE)+
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.11,linewidth=.62,show.legend=FALSE)+
    geom_point(aes(shape=measure),size=2.4)+
    geom_text(aes(x=label_x,label=signed),hjust=0,size=3.4,fontface="bold",show.legend=FALSE)+
    scale_shape_manual(NULL,values=c(ACE_H=16,nanopore_H=18),labels=samples)+
    scale_colour_manual(NULL,values=palette,labels=samples)+
    scale_y_continuous(breaks=labels$center,labels=if (separate) labels$printed else NULL)+
    scale_x_continuous(breaks=if (separate) -4:3 else -2:7)+
    coord_cartesian(xlim=limits,ylim=c(-.55,6.83),expand=FALSE)+
    labs(title=title,y=NULL,x="5hmCG slope (percentage points per SD)")+
    theme_minimal(base_size=11)+theme(axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
       panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
       panel.grid.major.x=element_line(colour="#DCE5ED",linewidth=.28),
       plot.title=element_text(size=12,colour=ink,face="bold"))
  if (separate) plot <- plot+annotate("text",x=-4,y=c(6.6,2.96),hjust=0,size=3.8,
       label=c("Normal trajectories in both tissues","Cortical losses by P39 endpoint"),
       colour=ink,fontface="bold")
  plot
}
tile <- plot_effects("dyad")
strand <- plot_effects("strand")
figure <- (tile | strand)+plot_layout(guides="collect")+plot_annotation(
    title="The 5hmCG association with TET preference depends on which tissue loses modification",
    subtitle="The two assays share CpGs within each row. The panels use separate score scales for dyads and strands.",
    caption=paste("Independent controls define loss of at least 20 points or stability within 5 points. Cortex spans P0 to P39 and cerebellum P12 to adulthood.",
       "Intervals use 19 chromosome omissions. Age, biological material and measurement technology all differ between the tissues.",sep="\n"),
    theme=theme(plot.title=element_text(size=16,face="bold",colour=ink),
          plot.subtitle=element_text(size=11,colour="#516476",margin=margin(3,0,5,0)),
          plot.caption=element_text(size=10,hjust=0,lineheight=1.2,colour="#516476",margin=margin(9,0,0,0)),
          plot.margin=margin(15,17,14,16))) & theme(legend.position="top")
ggsave(file.path(figures,"tissues.pdf"),figure,width=13.5,height=8.5,device=cairo_pdf)
ggsave(file.path(figures,"tissues.png"),figure,width=13.5,height=8.5,dpi=175)
cat("Saved two matched-site panels, labels and plot data in",figures,"\n")
