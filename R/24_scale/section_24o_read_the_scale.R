# 24_scale/section_24o_read_the_scale.R
# What changes when the same adult libraries are read on different scales?
# Unit: a date-level log2 contrast and a density-matched contrast between
# H3K27me3 regions and tiles measured in two independent evaluation dates.
# Inputs: 24f predictions, 24g regional shifts and 24j supported deciles.
# Outputs: tables/comparison/ and figures/scale_comparison.pdf and .png.
# Working directory: research/R
# Rscript 24_scale/section_24o_read_the_scale.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
folder <- peak_result_dir("24_scale","tables")
out <- file.path(folder,"comparison")
fig <- peak_result_dir("24_scale","figures")
dir.create(out,showWarnings=FALSE)
dir.create(fig,showWarnings=FALSE)
predictions <- fread(file.path(folder,"trace/predictions.tsv"))
effects <- fread("24_scale/tables/regions/by_date.tsv")
heldout <- fread(file.path(folder,"heldout/summary.tsv"))
blue <- "#286994"
rust <- "#B44E28"
ink <- "#303A46"
base <- theme_minimal(base_size=11)+theme(
  panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
  axis.title=element_text(size=10),plot.title=element_text(size=12,face="bold"),
  legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=9),
  legend.key.width=grid::unit(14,"pt"),plot.margin=margin(8,10,8,10))

# 24o.1  Focus on the unique, high-quality fragment estimate ----
# Black marks are observed total shifts. The blue and orange points
# show which definition better predicts each one, not just their mean.
p <- predictions[type=="frag_q30u"]
p <- melt(p,id.vars="date",measure.vars=c("observed_offset","predicted_share_scale",
          "predicted_original_per_fragment"),variable.name="estimate",value.name="change")
p[,estimate:=factor(estimate,levels=levels(estimate),labels=c("Observed","Coverage share","Per fragment"))]
p[,collection:=factor(as.character(date),levels=rev(sort(unique(as.character(date)))))]
write_precise(p,file.path(out,"offsets.tsv"))
print(p)
offset_plot <- ggplot(p,aes(change,collection,color=estimate,shape=estimate))+
  geom_vline(xintercept=0,linewidth=.45,color="#8E969F")+
  geom_point(size=2.7,position=position_dodge(width=.44,orientation="y"))+
  scale_color_manual(values=c(ink,blue,rust))+scale_shape_manual(values=c(15,16,17))+
  labs(title="A    Predicted versus observed offset",x="Log2 mutant / control",y=NULL)+base

# 24o.2  Show changes in the sign of the aggregate directly ----
# One line per date connects the earlier and corrected scales. The line
# for the earliest date crosses zero after the length term is removed.
dates <- effects[scale %in% c("share_q30u","depth_q30u") & set=="me3late"]
d <- dcast(dates,date~scale,value.var="effect")
d[,collection:=factor(as.character(date),levels=levels(p$collection))]
write_precise(d,file.path(out,"regions.tsv"))
region_plot <- ggplot(d,aes(y=collection))+
  geom_vline(xintercept=0,linewidth=.45,color="#8E969F")+
  geom_segment(aes(x=depth_q30u,xend=share_q30u,yend=collection),color="#B8BFC5",linewidth=1.2)+
  geom_point(aes(x=share_q30u,color="Coverage share"),shape=16,size=2.9)+
  geom_point(aes(x=depth_q30u,color="Per fragment"),shape=17,size=2.9)+
  scale_color_manual(values=c("Coverage share"=blue,"Per fragment"=rust))+
  guides(color=guide_legend(override.aes=list(shape=c(16,17))))+
  labs(title="B    H2AK119ub in late H3K27me3 peaks",x="Log2 mutant / control",y=NULL)+base

# 24o.3  Display the range across overlapping splits, never a confidence limit ----
# Require all six splits and 100 regions of each type per split.
# A midpoint contributes once, independent of the fragment's length.
m <- heldout[scale=="midpoint" & density=="per_readable_bp" & n_splits==6L &
              comparison %in% c("me3_all vs quiet_strict5","me3_all vs quiet_heldout_mutpeaks")]
m[,filter:=ifelse(grepl("strict5",comparison),"All mutant and consensus peaks",
                  "Mutant peaks from selection dates only")]
write_precise(m,file.path(out,"supported_deciles.tsv"))
print(m[,.(filter,decile,diff,diff_min,diff_max)])
stopifnot(nrow(m)>0L,all(m$diff_min<=m$diff & m$diff<=m$diff_max))
dodge <- position_dodge(width=.34)
density_plot <- ggplot(m,aes(decile,diff,color=filter,group=filter))+
  geom_hline(yintercept=0,color="#8E969F",linewidth=.45)+
  geom_linerange(aes(ymin=diff_min,ymax=diff_max),position=dodge,linewidth=.7)+
  geom_point(position=dodge,size=2.6)+
  scale_x_continuous(breaks=sort(unique(m$decile)))+
  scale_color_manual(values=c(ink,blue))+
  labs(title="C    Difference between H3K27me3 regions and quiet tiles",
       subtitle="Midpoint shares, mean and range across six date splits with at least 100 regions of each type",
       x="Control H2AK119ub density decile per non-N base",
       y="Log2 change in peaks\nminus change in tiles")+
  base+theme(panel.grid.major.y=element_line(color="#E7E9EC"),panel.grid.major.x=element_blank(),
             plot.subtitle=element_text(size=10))
figure <- (offset_plot+region_plot)/density_plot +
  plot_annotation(title="What the H2AK119ub denominator changes in adult cerebellum",
    caption="Panel C varies the H2AK119ub peak exclusion. Both filters exclude the same other marks within 5 kb.",
    theme=theme(plot.title=element_text(face="bold",size=15),
                plot.caption=element_text(size=9,hjust=0),plot.margin=margin(12,16,12,16)))
ggsave(file.path(fig,"scale_comparison.pdf"),figure,width=10.8,height=7.2,device=cairo_pdf)
ggsave(file.path(fig,"scale_comparison.png"),figure,width=10.8,height=7.2,dpi=180)
cat("Saved plot inputs in",out,"and the figure in",fig,"\n")
