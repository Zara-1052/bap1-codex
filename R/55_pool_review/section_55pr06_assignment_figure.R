# 55_pool_review/section_55pr06_assignment_figure.R
# Which whole-pool changes are as extreme as the actual labels?
# Unit: one adult or combined P12 and adult assignment.
# Inputs: both sets of 55pr05 assignment contrasts.
# Outputs: figures/label_exchanges.pdf, adult_positions.tsv and two_age_positions.tsv.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr06_assignment_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("55_pool_review/pool_assignments.R")
folder <- "55_pool_review/figures"
dir.create(folder,showWarnings=FALSE)
read_labels <- function(method) data.table::fread(file.path(pool_tables,paste0(method,"_assignments.tsv")),
    colClasses=c(early_bits="character",adult_bits="character"),data.table=FALSE)
adult <- read_labels("calibrated")
joint <- read_labels("binned")
ink <- "#18364a"
red <- "#AF4F27"
blue <- "#136893"

# 1. A one marks a reversal. Group the choices by number of adult
# label exchanges. Keep the reference observation in both counts.
observed <- adult$adult_effect[adult$adult_bits=="0000"]
points <- adult %>% mutate(reversals=nchar(gsub("0","",adult_bits)),
       extreme=abs(adult_effect)>=abs(observed)-1e-9) %>%
       arrange(reversals,adult_effect) %>% mutate(y=17L-row_number(),signed=sprintf("%+.2f",adult_effect))
write_precise(points,file.path(folder,"adult_positions.tsv"))
style <- theme_minimal(base_size=11)+theme(plot.title=element_text(face="bold",colour=ink,size=12.5),
   plot.subtitle=element_text(size=10,colour="#456374"),panel.grid.minor=element_blank(),
   axis.title=element_text(size=10,colour=ink),axis.text=element_text(size=9,colour=ink))
a <- ggplot(points,aes(adult_effect,y))+
    geom_vline(xintercept=0,colour="#A2B5C3")+
    geom_vline(xintercept=c(observed,-observed),linetype=2,colour=red,linewidth=.4)+
    geom_segment(aes(x=0,xend=adult_effect,yend=y),colour="#C0D1DC",linewidth=1.3)+
    geom_point(aes(colour=extreme),size=2.6)+
    geom_text(aes(label=signed,x=adult_effect+.85*sign(adult_effect),hjust=as.numeric(adult_effect<0)),
         size=3.1,colour=ink)+scale_colour_manual(values=c(blue,red),guide="none")+
    scale_y_continuous(breaks=points$y,labels=points$adult_bits)+
    coord_cartesian(xlim=c(-19,20),expand=FALSE,ylim=c(.45,16.55))+
    labs(title="A   Adult contrast after recalibration",
      subtitle=sprintf("%d of %d assignments at least as large in magnitude",sum(points$extreme),nrow(points)),
      x="KR minus Ac, adult effect (percentage points)",y="Adult labels")+style

# 2. The two-age question uses binned controls. Outline positions
# whose absolute age interaction reaches the observed magnitude.
codes <- rownames(bit_matrix)
reference <- joint$interaction[joint$early_bits=="0000" & joint$adult_bits=="0000"]
tiles <- joint %>% mutate(x=match(adult_bits,codes),y=17L-match(early_bits,codes),
       extreme=abs(interaction)>=abs(reference)-1e-9)
write_precise(tiles,file.path(folder,"two_age_positions.tsv"))
b <- ggplot(tiles,aes(x,y))+
    geom_tile(aes(fill=interaction),colour="white",linewidth=.22)+
    geom_tile(data=filter(tiles,extreme),width=1,height=1,fill=NA,colour=ink,linewidth=.6)+
    scale_fill_gradient2("Interaction (points)",low=blue,mid="#F7F7F5",high=red,midpoint=0)+
    scale_x_continuous(breaks=1:16,labels=codes,expand=c(0,0))+
    scale_y_continuous(breaks=16:1,labels=codes,expand=c(0,0))+
    labs(title="B   Adult minus P12, binned comparison",
         subtitle=sprintf("Outlines mark %d of %d equally or more extreme assignments",sum(tiles$extreme),nrow(tiles)),
         x="Adult labels",y="P12 labels")+style+
    theme(axis.text.x=element_text(angle=65,hjust=1),legend.position="bottom",
          legend.key.width=grid::unit(1.15,"cm"))
figure <- (a | b)+plot_annotation(title="The recorded adult contrast is the most negative of sixteen assignments",
   subtitle="A 1 exchanges the DNA labels for a whole pair. Read the digits as F1, F2, M1, M2. The recorded labels are 0000.",
   caption=paste("KR denotes higher H3K4me3 and RING1B. Ac denotes lower H3K27ac. The two groups are disjoint. Genotype effects are mutant minus control.",
     "The gain screen is rebuilt at every assignment. Chromatin labels stay fixed. P12 suffixes are a grouping convention.",sep="\n"),
   theme=theme(plot.title=element_text(face="bold",size=16,colour=ink),plot.margin=margin(16,18,15,16),
     plot.subtitle=element_text(size=11,colour="#456374",margin=margin(4,0,10,0)),
     plot.caption=element_text(size=10,hjust=0,colour="#456374",lineheight=1.2)))
ggsave(file.path(folder,"label_exchanges.pdf"),figure,width=12.5,height=7.4,device=cairo_pdf)
cat("Saved all adult and two-age assignments in",folder,"\n")
