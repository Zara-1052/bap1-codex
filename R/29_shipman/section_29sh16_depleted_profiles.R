# 29_shipman/section_29sh16_depleted_profiles.R
# How much of the apparent depleted-cell enrichment remains after subtracting input?
# Unit    one library ratio or IP minus input estimate at high versus low H3K27me3 or H3K9me3
# Inputs  29sh11 adjusted intergenic library ratios and Welch intervals, 29sh12 common-read sensitivity
# Outputs all three plot tables and figures/recovery.pdf and .png
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh16_depleted_profiles.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
library(ggplot2)
library(patchwork)
figures <- "29_shipman/figures"
dir.create(figures,showWarnings=FALSE)
readouts <- fread(file.path(out,"shipman_input_libraries.tsv.gz"))
estimates <- fread(file.path(out,"shipman_input_effects.tsv"))
common <- fread(file.path(out,"shipman_subset_contrasts.tsv"))
selector_names <- c("H3K27me3","H3K9me3")
assay_names <- c(mq3_input="Input DNA",mq3_H3K36me3="H3K36me3 IP")
blue <- "#135F80"
orange <- "#AA4B19"
style <- theme_minimal(base_size=11)+theme(
    panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
    strip.text=element_text(face="bold"),legend.position="bottom",legend.title=element_blank(),
    plot.title=element_text(size=12,face="bold"),plot.title.position="plot",
    plot.subtitle=element_text(size=10),axis.text=element_text(colour="#263342"),
    legend.margin=margin(0,0,0,0),plot.margin=margin(7,10,7,10))

# 29sh16.1  Show each input and IP on the identical genomic strata ----
# Values above zero mean higher recovered signal in the top tenth of
# the selecting mark. The same three IP and three input libraries are
# measured for both selectors. Their replicate indices are unpaired.
d <- readouts[region=="intergenic" & match=="adjusted" & assay %in% names(assay_names)]
d[,label:=assay_names[assay]]
d[,row:=3L-rep+ifelse(assay=="mq3_input",.17,-.17)+(library-2L)*.105]
print(d[,.(mean=mean(log_ratio),n=.N),by=.(selector,rep,label)])
write_precise(d,file.path(out,"plot_library_ratios.tsv"))
libraries <- ggplot(d,aes(log_ratio,row,colour=label,shape=factor(library)))+
  geom_vline(xintercept=0,colour="#7B858D",linewidth=.4)+geom_point(size=2.4,alpha=.95)+
  facet_wrap(~selector,nrow=1)+
  scale_x_continuous(breaks=seq(-.5,3,.5),limits=c(-.75,2.95))+
  scale_colour_manual(values=c("Input DNA"=blue,"H3K36me3 IP"=orange))+
  scale_shape_manual(values=c(16,17,15),name="Library")+
  scale_y_continuous(breaks=1:2,labels=c("Selector 2","Selector 1"),limits=c(.65,2.35))+
  labs(title="A    High versus low signal in matched intergenic windows",
       subtitle="Same mapping procedure and MAPQ ≥3 for the three IP and three input libraries",
       x="Log2 high / low mean",y=NULL)+style+
  theme(legend.title=element_text(size=10),panel.spacing=grid::unit(24,"pt"),
        panel.background=element_rect(fill="#F8FAFC",colour=NA)) + guides(colour=guide_legend(title=NULL))

# 29sh16.2  Compare the two uncertainties without combining them ----
# The primary intervals use library-to-library variability. The
# alternative reference has only one IP, so the lower panel shows
# variation across chromosome omissions only.
b <- estimates[region=="intergenic" & match=="adjusted" & filter=="mq3" & IP=="resampled"]
b[,label:=paste(selector,rep,sep="   ·   ")]
b[,row:=5L-.I]
write_precise(b,file.path(out,"plot_welch.tsv"))
welch <- ggplot(b,aes(effect,row))+
   geom_vline(xintercept=0,linetype=2,colour="#66727D",linewidth=.45)+
   geom_segment(aes(x=low,xend=high,yend=row),colour=blue,linewidth=.85)+geom_point(colour=blue,size=2.4)+
   scale_x_continuous(breaks=seq(-.4,.8,.2),limits=c(-.5,.82))+
   scale_y_continuous(breaks=b$row,labels=b$label)+
   labs(title="B    IP minus input on the laboratory index",subtitle="Three IPs and three inputs, MAPQ ≥3, 95% Welch intervals",
        x="Difference of log2 ratios",y=NULL)+style

c <- common[region=="intergenic" & match=="adjusted" & method=="mq30" & selector=="H3K27me3" &
            index %in% c("hard","full")]
c[,label:=ifelse(index=="hard","Laboratory","Full")]
c[,row:=3L-selector_rep+ifelse(index=="hard",.12,-.12)]
print(c[,.(selector_rep,label,estimate,chr_low,chr_high)])
write_precise(c,file.path(out,"plot_reference.tsv"))
reference <- ggplot(c,aes(estimate,row,colour=label))+
   geom_vline(xintercept=0,linetype=2,colour="#66727D",linewidth=.45)+
   geom_segment(aes(x=chr_low,xend=chr_high,yend=row),linewidth=.85)+geom_point(size=2.4)+
   scale_x_continuous(breaks=seq(-.4,.8,.2),limits=c(-.5,.82))+
   scale_colour_manual(values=c("Laboratory"=blue,"Full"=orange),breaks=c("Laboratory","Full"))+
   scale_y_continuous(breaks=1:2,labels=c("H3K27me3   ·   2","H3K27me3   ·   1"),limits=c(.65,2.35))+
   labs(title="C    IP minus input on both indexes",subtitle="One IP and two inputs, MAPQ ≥30, chromosome intervals",
        x="Difference of log2 ratios",y=NULL)+style
figure <- libraries/(welch+reference)+plot_layout(heights=c(1.05,1))+
  plot_annotation(title="DNA recovery in the quintuple-loss cell line",
      subtitle="An independent CUT&RUN library defines each high and low set. Each window spans 10 kb.",
      caption="Lines in C describe uncertainty across chromosomes with fixed weights. Both indexes use the same sampled read pairs.",
      theme=theme(plot.title=element_text(size=16,face="bold"),plot.subtitle=element_text(size=11),
        plot.caption=element_text(hjust=0,size=9.5),plot.margin=margin(12,15,12,15)))
ggsave(file.path(figures,"recovery.pdf"),figure,width=11,height=7.1,device=cairo_pdf)
ggsave(file.path(figures,"recovery.png"),figure,width=11,height=7.1,dpi=180)
cat("Saved the recovery figure and plotted data in",figures,"and",out,"\n")
