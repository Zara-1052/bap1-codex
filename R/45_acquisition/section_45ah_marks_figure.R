# 45_acquisition/section_45ah_marks_figure.R
# Do chromatin shifts distinguish the direction of a large adult DNA response?
# Unit: a selected 500 bp tile, or the mean change across such tiles.
# Inputs: 45i–k split and aggregate results, 45x pilot comparisons.
# Outputs: 45_acquisition/figures/marks.pdf and tables/mark_{figure,bars,lines}.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45ah_marks_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "45_acquisition/tables"
figures <- "45_acquisition/figures"
dir.create(figures,showWarnings=FALSE)
read_plot <- function(name) data.table::fread(file.path(tables,paste0(name,".tsv.gz")),
                                           data.table=FALSE,na.strings="NA")
selections <- data.frame(panel=rep(c("gain20","loss20"),c(4,2)),
    selection=c("both","k4_alone","ring_alone","neither","ac","ac_loss"),
    label=c("Both higher","H3K4me3 only","RING1B only","Neither","H3K27ac higher","H3K27ac lower"))
fill <- c(lower="#146b89",near="#d6e0e8",higher="#bd592e")
colors <- c(evoC="#193245",b1="#348878",b2="#82518f")
data.table::setDTthreads(1L)

# 1. The frequency bars use the first assignment. Estimate the mean
# with all four complementary assignments in evoC and two per pilot pair.
first <- read_plot("reach_splits") %>% filter(model=="main",early==1,late==1) %>%
  transmute(panel=group,selection=signal,n,lower=n_adult_down5,near=n-n_adult_down5-n_adult_up5,higher=n_adult_up5)
all_sets <- read_plot("reach") %>% filter(model=="main",measure=="total_adult") %>%
  transmute(panel=group,selection=signal,evoC=value,lo,hi,evo_min=n_min,evo_max=n_max)
pilot <- read_plot("outside") %>% filter(measure=="pilot",definition=="lab_tiles",against=="") %>%
  transmute(panel=paste0(group,20),selection=signal,mode,value,lo,hi,n_min,n_max)
join <- c("panel","selection")
plot_data <- selections %>% left_join(first,by=join,relationship="one-to-one") %>%
  left_join(all_sets,by=join,relationship="one-to-one")
for (pair in c("b1","b2")) {
  summary <- pilot %>% filter(mode==pair) %>% select(-mode)
  names(summary)[3:7] <- c(pair,paste(pair,c("lo","hi","n_min","n_max"),sep="_"))
  plot_data <- left_join(plot_data,summary,by=join,relationship="one-to-one")
}
stopifnot(!anyNA(plot_data),all(with(plot_data,lower+near+higher==n)))
print(plot_data[c("label","n","lower","higher","evoC","b1","b2")])
write_precise(plot_data,file.path(tables,"mark_figure.tsv"))

# 2. Reconstruct the boundaries, label offsets and all 18 intervals.
# Only label a bar where it occupies over 6.5% of the 100% width.
bars <- lines <- list()
for (panel in c("gain20","loss20")) {
  d <- filter(plot_data,.data$panel==.env$panel)
  left <- rep(0,nrow(d))
  for (category in names(fill)) {
    width <- 100*d[[category]]/d$n
    bars[[length(bars)+1L]] <- data.frame(panel,index=seq_len(nrow(d)),label=d$label,n=d$n,category,
        left,right=left+width,text=ifelse(width>6.5,sprintf("%.0f%%",width),""))
    left <- left+width
  }
  for (assay in names(colors)) {
    prefix <- if (assay=="evoC") "" else paste0(assay,"_")
    offset <- c(evoC=-.2,b1=0,b2=.2)[[assay]]
    lines[[length(lines)+1L]] <- data.frame(panel,label=d$label,assay,y=seq_len(nrow(d))+offset,
           value=d[[assay]],lo=d[[paste0(prefix,"lo")]],hi=d[[paste0(prefix,"hi")]])
  }
}
bars <- bind_rows(bars)
lines <- bind_rows(lines)
stopifnot(min(lines$lo)>= -16,max(lines$hi)<=28)
write_precise(bars,file.path(tables,"mark_bars.tsv"))
write_precise(lines,file.path(tables,"mark_lines.tsv"))

# 3. Align each cohort across panels. The intervals vary genomic
# locations while holding the sampled mice fixed.
style <- theme_minimal(base_size=11.5)+theme(plot.title=element_text(size=11.5,face="bold",colour="#193245"),
      legend.position="top",legend.title=element_blank(),panel.grid.minor=element_blank(),
      legend.text=element_text(size=9),axis.title=element_text(size=10.5),legend.key.size=grid::unit(10,"pt"),
      legend.margin=margin(1,1,1,1),plot.margin=margin(7,8,7,7))
frequency_plot <- function(name,title) {
  x <- bars[bars$panel==name, ]
  labels <- x[x$category=="lower", ]
  ggplot(x)+geom_rect(aes(xmin=left,xmax=right,ymin=index-.31,ymax=index+.31,fill=category),
                      colour="white",linewidth=.2)+
    geom_text(aes((left+right)/2,index,label=text,colour=category),size=3.1,fontface="bold")+
    scale_fill_manual(values=fill,breaks=names(fill),labels=c("Lower by >5","Within 5 points","Higher by >5"))+
    scale_colour_manual(values=c(lower="white",higher="white",near="#193245"),guide="none")+
    scale_x_continuous(limits=c(0,100),expand=c(0,0),breaks=seq(0,100,25),labels=function(n) paste0(n,"%"))+
    scale_y_reverse(breaks=labels$index,labels=paste0(labels$label," (",format(labels$n,big.mark=",",trim=TRUE),")"),
                    limits=c(nrow(labels)+.5,.5),expand=c(0,0)) +
    labs(title=title,x=if (name=="loss20") "Adult differences by window" else NULL,y=NULL)+style+
    theme(panel.grid=element_blank(),legend.position=if (name=="gain20") "top" else "none")
}
interval_plot <- function(name,title) {
  x <- lines[lines$panel==name, ]
  z <- x[x$assay=="evoC", ]
  ggplot(x,aes(value,y,colour=assay))+
    geom_vline(xintercept=0,linetype=2,colour="#708494")+
    geom_hline(yintercept=seq(1.5,nrow(z)-.5,1),colour="#dfe6eb")+
    geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.5)+geom_point(aes(shape=assay),size=2.2)+
    geom_text(data=z,aes(x=ifelse(value<0,lo-1,hi+1),hjust=as.numeric(value<0),
                         label=sprintf("%+.1f",value)),size=3.1,fontface="bold")+
    scale_colour_manual(values=colors,breaks=names(colors),labels=c("evoC","WGBS pair 1","WGBS pair 2"))+
    scale_shape_manual(values=c(evoC=16,b1=15,b2=18),breaks=names(colors),labels=c("evoC","WGBS pair 1","WGBS pair 2"))+
    scale_x_continuous(limits=c(-17,28),breaks=c(-10,0,10,20),expand=c(0,0))+
    scale_y_reverse(limits=c(nrow(z)+.5,.5),breaks=NULL,expand=c(0,0))+
    labs(title=title,x=if (name=="loss20") "Percentage points" else NULL,y=NULL)+style+
    theme(panel.grid=element_blank(),legend.position=if (name=="gain20") "top" else "none")
}
a <- frequency_plot("gain20","A   Where controls normally gain modified CG")
b <- interval_plot("gain20","B   Mean difference in modified CG")
c_plot <- frequency_plot("loss20","C   Where controls normally lose modified CG")
d <- interval_plot("loss20","D   Mean difference in modified CG")
low <- filter(plot_data,selection=="ac_loss")
caption <- paste0("A and C use rounded frequencies for the first split. At lower H3K27ac, ",low$lower," of ",
  format(low$n,big.mark=",")," windows lost over five points.\n",
  "In A and B the H3K4me3 and RING1B threshold is a log₂ increase over 0.5. C and D omit intermediate and low-count windows.\n",
  "B and D average all eligible assignments. Bars show 95% chromosome intervals. The four male pilot donors also contributed to adult evoC.\n",
  "Coverage varies by assay, especially in WGBS pair 2. The table includes both the smallest and largest eligible sets.")
combined <- a+b+c_plot+d+plot_layout(ncol=2,widths=c(1.14,1),heights=c(2,1))+
  plot_annotation(title="Chromatin changes distinguish large DNA shifts in both directions",
     subtitle="Adult Bap1 mutant minus control    /    500 bp windows    /    groups defined in separate normal DNA samples",
     caption=caption,theme=theme(plot.title=element_text(size=15.2,face="bold",colour="#193245"),
       plot.subtitle=element_text(size=10.5,colour="#526678"),
       plot.caption=element_text(size=9.2,hjust=0,lineheight=1.22,colour="#526678")))
ggsave(file.path(figures,"marks.pdf"),combined,width=11.8,height=7.8,device=cairo_pdf)
cat("Saved marks.pdf and its three data tables in",dirname(tables),"\n")
