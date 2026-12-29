# 88_maturation/section_88m17_normal_gap.R
# Do the two window classes separate more at the core or in the surroundings?
# Unit: a reference or laboratory group mean with genomic 95% interval and measured samples.
# Inputs: 88m15 extended_levels.tsv and 88m16 figure_values.tsv and figure_samples.tsv.
# Outputs: figures/normal_gap.{pdf,svg,png}, earlier.pdf, estimates.tsv, symbols.tsv and labels.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m17_normal_gap.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
folder <- "88_maturation/figures"
dir.create(folder,showWarnings=FALSE)
tables <- "88_maturation/tables"
values <- read.delim(file.path(tables,"figure_values.tsv"))
samples <- read.delim(file.path(tables,"figure_samples.tsv"))
levels <- read.delim(file.path(tables,"extended_levels.tsv"))
ink <- "#102F47"
grey <- "#50637A"
colours <- c(KR="#883D74",Ac="#007A77",core="#175894",outer="#B25B16")
labels <- c(KR="H3K4me3 and RING1B higher",Ac="H3K27ac lower",core="Core",outer="3–12.5 kb on either side")

# 1. Leave a gap between external and laboratory studies. The two
# rows for each sample show window groups on the left and the two
# Ac-minus-KR gaps on the right. Offset individuals vertically only.
row_key <- values %>% distinct(profile,label,source) %>%
   mutate(y=c(9.4,8.4,7.4,6.4,5.4,3.8,2.8,1.45,.45),row=paste(source,"  ",label))
estimates <- values %>% filter(metric!="D") %>% left_join(row_key,by=c("profile","label","source")) %>%
   mutate(panel=ifelse(metric %in% c("KR","Ac"),0L,1L),height=y+ifelse(metric %in% c("KR","core"),.17,-.17))
symbols <- samples %>% select(-D) %>%
    tidyr::pivot_longer(c(KR,Ac,core,outer),names_to="metric",values_to="x") %>%
    left_join(select(estimates,profile,metric,panel,height),by=c("profile","metric"),relationship="many-to-one") %>%
    group_by(profile,metric) %>% filter(n()>1) %>% arrange(pool,.by_group=TRUE) %>%
    mutate(y=height+seq(-.108,.108,length.out=n()),earlier_y=height+seq(-.09,.09,length.out=n())) %>% ungroup()
counts <- levels %>% group_by(arm) %>% summarize(min=min(n),max=max(n),.groups="drop") %>%
    mutate(first_min=ifelse(arm=="KR",547,1480),first_max=ifelse(arm=="KR",576,1602),
           change=max-first_max)
print(counts)
write_precise(estimates,file.path(folder,"estimates.tsv"))
write_precise(symbols,file.path(folder,"symbols.tsv"))
write_precise(counts,file.path(folder,"labels.tsv"))

# 2. These panels have different units. Both use a line for the
# percentile interval. Circles show each available lab pool or He mouse.
panel_plot <- function(which,first) {
  summary <- estimates[estimates$panel==which,]
  dots <- symbols[symbols$panel==which,]
  left <- which==0L
  shown <- if (left) c("KR","Ac") else c("core","outer")
  if (first) dots$y <- dots$earlier_y
  points <- geom_point(data=dots,aes(x,y,colour=metric),inherit.aes=FALSE,show.legend=FALSE,
                  shape=21,fill="white",size=if (first) 1.7 else 1.48,stroke=.62)
  title <- if (left) "A    Modified CG in the 500 bp core" else "B    Difference between groups (Ac − KR)"
  horizontal <- if (left) "Modified CG (%)" else "Difference in modified CG (percentage points)"
  span <- if (left) c(18,81) else c(-11.5,21.5)
  ticks <- if (left) seq(20,80,10) else seq(-10,20,5)
  axis_labels <- if (left) row_key$row else rep("",nrow(row_key))
  g <- ggplot(summary,aes(mean,height,colour=metric,shape=metric))+
    annotate("rect",xmin=-Inf,xmax=Inf,ymin=-.1,ymax=1,fill="#ECF3FA")+
    geom_hline(yintercept=4.6,colour="#A6B7C1",linewidth=.45)
  if (!left) g <- g+geom_vline(xintercept=0,colour="#8493A2",linewidth=.45)
  g <- g+geom_segment(aes(x=lo,xend=hi,yend=height),linewidth=.94,lineend="round")
  if (first) g <- g+points
  g <- g+geom_point(size=2.7)
  if (!first) g <- g+points
  if (!left) g <- g+geom_text(data=filter(summary,profile=="adult_M"),
      aes(x=hi+.6,y=height,label=sprintf("%+.1f",mean),colour=metric),inherit.aes=FALSE,
      hjust=0,size=3.4,fontface="bold",show.legend=FALSE)
  g+scale_x_continuous(breaks=ticks)+scale_y_continuous(breaks=row_key$y,labels=axis_labels)+
    coord_cartesian(xlim=span,ylim=c(-.2,10),expand=FALSE)+
    scale_colour_manual(values=colours,breaks=shown,labels=labels[shown])+
    scale_shape_manual(values=c(KR=16,Ac=15,core=16,outer=15),breaks=shown,labels=labels[shown])+
    labs(title=title,x=horizontal,y=NULL,colour=NULL,shape=NULL)+theme_classic(base_size=11)+
    theme(axis.line.y=element_blank(),axis.line.x=element_line(colour="#CBD6DE"),
      axis.ticks.y=element_blank(),axis.text.y=element_text(colour=ink,size=10.4),
      axis.title=element_text(colour=ink),axis.text.x=element_text(colour=grey),
      panel.grid.major.x=element_line(colour="#DBE3EB",linewidth=.36),
      plot.title=element_text(colour=ink,face="bold",size=12.3),
      legend.position="top",legend.justification="left",legend.text=element_text(size=9.4,colour=ink),
      legend.margin=margin(2,0,5,0),legend.key.width=grid::unit(13,"pt"),plot.margin=margin(8,12,10,6))
}

# 3. The initial figure reused counts from an earlier population.
# Keep that label and the old symbol order in a separate file.
for (version in c("normal_gap","earlier")) {
  first <- version=="earlier"
  label <- function(arm) {
    v <- counts[counts$arm==arm,]
    endpoints <- if (first) c(v$first_min,v$first_max) else c(v$min,v$max)
    paste(format(endpoints,big.mark=",",trim=TRUE),collapse="–")
  }
  title <- if (first) "Earlier layout    /    Two groups with similar cores diverge in adult mutants" else
                 "Normally similar gains in modified CG diverge after Bap1 loss"
  note <- paste("Filled symbols are means. Lines show 95% chromosome intervals. Open circles show four lab pools or two He mice per group.",
    "Laas has one preparation per age. Liu combines 96 nuclei. The external studies differ in age, tissue preparation and assay.",
    sprintf("Each assignment includes %s KR and %s Ac windows. Separate lab controls supplied the match.",label("KR"),label("Ac")),sep="\n")
  if (first) note <- paste("Historical only. The maxima below predate the final common-site filter.",note,sep="\n")
  plot <- panel_plot(0L,first)+panel_plot(1L,first)+plot_layout(ncol=2)+
     plot_annotation(title=title,subtitle="The two groups were matched on control DNA and the measured H2AK119ub increase.",
          caption=note,theme=theme(plot.title=element_text(size=17,face="bold",colour=ink),
          plot.subtitle=element_text(size=11.5,colour=grey,margin=margin(t=5,b=12)),
          plot.caption=element_text(size=10,hjust=0,colour=grey,lineheight=1.26,margin=margin(t=9)),
          plot.margin=margin(16,15,14,16)))
  ggsave(file.path(folder,paste0(version,".pdf")),plot,width=13.7,height=7.85,device=cairo_pdf)
  if (!first) {
    ggsave(file.path(folder,"normal_gap.svg"),plot,width=13.7,height=7.85,device=grDevices::svg)
    ggsave(file.path(folder,"normal_gap.png"),plot,width=13.7,height=7.85,dpi=170)
  }
  cat("Saved",version,"in",folder,"\n")
}
