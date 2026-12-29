# 27_esc/section_27t_spike_figure.R
# What would the ESC positive control look like if only relative
# measurements were available? Compare the four cerebellar dates.
# Unit: one ESC library pair or one cerebellar collection date.
# Inputs: 27q–r on the non-vector WT peaks, all fragments and ESC mask.
# Outputs: figures/esc_positive_control.pdf and PNG, and all plotted
# points, mean markers and chromosome ranges in tables/plot/.
# Working directory: research/R
# Rscript 27_esc/section_27t_spike_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
base <- "27_esc/tables/composition/nonvector"
out <- "27_esc/tables/plot"
fig <- "27_esc/figures"
dir.create(out,showWarnings=FALSE)
dir.create(fig,showWarnings=FALSE)
effects <- fread(file.path(base,"pair_effects.tsv"))[mode=="all" & mask=="esc"]
contrasts <- fread(file.path(base,"contrasts.tsv"))[mode=="all" & mask=="esc" & contrast=="me3_only-quiet"]
adult <- fread(file.path(base,"cerebellum_date_effects_used.tsv"),colClasses=list(character="date"))
order <- c("me3_only","ub_other","flank","active","quiet_genic","quiet_inter")
regions <- c("H3K27me3 only","Other H2AK119ub peaks","Flanks to 5 kb",
             "Active sites (H3K27ac)","Quiet genic","Quiet intergenic")
classes <- c("ESC H2AK119ub","ESC H3K27me3","ESC H3K36me2","ESC input","Adult H2AK119ub")
palette <- c(share="#2373BA",spike="#DC6419",adult="#008A75",input="#4F555E")
shapes <- c(rep1=21,rep2=22,date=23,input=21)

# 27t.1  Keep the common selection but change the numerator scale ----
# Each pair contributes two coordinates at a fixed genomic category.
# The vertical separation distinguishes estimates using the same reads.
paired <- melt(effects[mark %in% c("ub","tri") & group %in% order],
       id.vars=c("mark","group","pair"),measure.vars=c("log2_share","log2_rx"),
       variable.name="scale",variable.factor=FALSE)
paired[,`:=`(panel=fifelse(mark=="ub","A","B"),series=fifelse(scale=="log2_share","share","spike"),
            symbol=pair,observation=pair)]
paired[,y:=7L-match(group,order)+fifelse(series=="share",.14,-.14)]
keys <- c("panel","series","group","symbol","observation","value","y")
esc <- paired[,..keys]
shares <- copy(esc[panel=="A" & series=="share"])
shares[,panel:="C"]
cerebellum <- melt(adult,id.vars="date",measure.vars=order,variable.name="group",variable.factor=FALSE)
cerebellum[,`:=`(panel="C",series="adult",symbol="date",observation=date,y=7L-match(group,order)-.14)]
points <- rbind(esc,shares,cerebellum[,..keys])
means <- points[,.(value=mean(value),n=.N),by=.(panel,series,group,y)]

# 27t.2  Subtract quiet from domain changes on the same library scale ----
# Bars show the range after omitting a chromosome. H3K36me2 is a
# measured mark in this perturbation, not an assumed negative control.
input <- effects[mark=="input"]
reference <- input[group=="me3_only",log2_share]-input[group=="quiet",log2_share]
bars <- contrasts[,.(panel="D",series="share",group=mark,symbol=pair,observation=pair,
     value=estimate,y=6L-match(mark,c("ub","tri","di")),minimum=chrom_min,maximum=chrom_max)]
additional <- rbind(
   data.table(panel="D",series="input",group="input",symbol="input",observation="input",value=reference,y=2L),
   adult[,.(panel="D",series="adult",group="ub",symbol="date",observation=date,
            value=get("me3_only-quiet"),y=1L)])
points <- rbind(points,bars[,..keys],additional)
means <- rbind(means,additional[series=="adult",.(value=mean(value),n=.N),by=.(panel,series,group,y)])
print(points[panel=="D",.(series,group,observation,value)])
write_precise(points,file.path(out,"points.tsv"))
write_precise(means,file.path(out,"means.tsv"))
write_precise(bars,file.path(out,"omission_ranges.tsv"))

# 27t.3  Display all points, including those with near-zero changes ----
draw_panel <- function(letter,title,labels,xlab) {
  selected <- points[panel==letter]
  central <- means[panel==letter]
  whiskers <- bars[panel==letter]
  ggplot(selected,aes(value,y))+
    geom_vline(xintercept=0,linewidth=.42,colour="#8B9199")+
    geom_segment(data=whiskers,aes(x=minimum,xend=maximum,y=y,yend=y),
                 inherit.aes=FALSE,linewidth=1.8,colour="#8EBCDE",lineend="round")+
    geom_point(aes(fill=series,shape=symbol),size=3,stroke=.5,colour="white")+
    geom_segment(data=central,aes(x=value,xend=value,y=y-.095,yend=y+.095,colour=series),
                 linewidth=.9,inherit.aes=FALSE)+
    scale_fill_manual(values=palette)+scale_colour_manual(values=palette)+scale_shape_manual(values=shapes)+
    scale_y_continuous(breaks=seq_along(labels),labels=rev(labels),
             limits=c(.54,length(labels)+.58),expand=c(0,0))+
    labs(title=paste(letter,title),x=xlab,y=NULL)+
    theme_minimal(base_size=10.5)+theme(legend.position="none",panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),axis.text=element_text(colour="#27313F"),
        axis.title.x=element_text(size=9),plot.title=element_text(size=11,face="bold"))
}
a <- draw_panel("A","  ESC H2AK119ub",regions,"log2 KO / WT")
b <- draw_panel("B","  ESC H3K27me3",regions,"log2 KO / WT")
c <- draw_panel("C","  ESC and cerebellar H2AK119ub shares",regions,"log2 mutant / control share")
d <- draw_panel("D","  Domains relative to quiet chromatin",classes,"Domain minus quiet change (log2)")
figure <- (a+b)/(c+d)+plot_annotation(
  title="A spike-in distinguishes absolute gain from loss of library share",
  subtitle="Blue shows ESC share, orange shows ChIP-Rx, green shows adult cerebellar share and gray marks the input.",
  caption=paste("Circles and squares mark the two ESC pairs. Diamonds mark collection dates. Vertical ticks show means.",
                "Horizontal bars show chromosome omission ranges. ESC reads from Conway et al. (2021).",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=14),plot.subtitle=element_text(size=10),
              plot.caption=element_text(size=9,hjust=0),plot.margin=margin(13,15,12,16)))
ggsave(file.path(fig,"esc_positive_control.pdf"),figure,width=11.6,height=8.4)
ggsave(file.path(fig,"esc_positive_control.png"),figure,width=11.6,height=8.4,dpi=170)
cat("Saved the positive-control figure in",fig,"\n")
