# 39_trans/section_39u3_mark_figures.R
# Which shifts reflect the choice of labels or of contact distance?
# Unit  a 25 kb mark-score comparison, a rank cell or a genomic omission
# Inputs  39t5–7 high/low block sums, estimates and matrix values
# Outputs  39_trans/figures/{contact_scores,saddle_maps}.pdf and
#          39_trans/tables/saddle/{score_plot.tsv,map_plot.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39u3_mark_figures.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("34_regional/figure_values.R")
folder <- "39_trans/tables/saddle"
figures <- "39_trans/figures"
dir.create(figures,showWarnings=FALSE,recursive=TRUE)
results <- fread(file.path(folder,"resampled.tsv"))
values <- fread(file.path(folder,"display_cells.tsv.gz"))
marks <- c(K119ub="H2AK119ub",K27me3="H3K27me3",K27ac="H3K27ac")
ranges <- c(trans="Other chromosomes",longcis="Same, ≥3 Mb",shortcis="Same, 75 kb to <1 Mb")

# 39u3.1  Draw the genomic uncertainty on the measured log scale ---------
# Only the labels differ within a pair of plotted points. Both versions
# use the same merged Hi-C maps, with correlated genomic blocks.
score <- results[width==4L]
score[, age := factor(timepoint,levels=c("P13","adult"),labels=c("P13","Adult"))]
score[, `:=`(where=factor(regime,levels=names(ranges),labels=ranges),
          label=factor(partition,levels=c("fixedctrl","own"),labels=c("Control labels","Own labels")),
          y=4-match(mark,names(marks))+ifelse(partition=="fixedctrl",.13,-.13))]
write_precise(score,file.path(folder,"score_plot.tsv"))
panel <- ggplot(score,aes(log2_mut_over_ctrl,y,color=label)) +
    geom_vline(xintercept=0,linetype=2,color="grey55",linewidth=.35) +
    geom_segment(aes(x=boot_lo,xend=boot_hi,yend=y),linewidth=.75) +
    geom_point(size=2.4) + facet_grid(age~where) +
    scale_color_manual(values=c(blue,rust)) +
    scale_y_continuous(breaks=1:3,labels=unname(rev(marks)),limits=c(.55,3.45)) +
    labs(title="Contacts among high signal bins relative to high–low contacts",
       subtitle="Within each mark, assign both maps by the control ranking or rank each map separately.",
       x="Log₂ ratio of mutant to control association scores",y=NULL,
       caption="Bars show the central 95% of paired 20 Mb block resamples. They measure genomic variation within the merged libraries.") +
    axis_theme + theme(strip.text=element_text(face="bold",color=ink),panel.spacing=grid::unit(1.05,"lines"))
ggsave(file.path(figures,"contact_scores.pdf"),panel,width=10,height=5.65,device=grDevices::cairo_pdf)

# 39u3.2  Show all 40 inner quantile groups on the same axes -------------
# Each cell is the mean normalized contact, including valid zero-contact
# cells. Both maps use the control ranks. Missing cells are gray.
selected <- values[timepoint=="adult" & mark=="K27me3" & partition=="fixedctrl" &
                  regime%in%c("shortcis","longcis")]
plot_values <- melt(selected,id.vars=c("row","column","regime"),
                   measure.vars=c("ctrl","mut","delta"),variable.name="map",value.name="score")
plot_values[, `:=`(display=factor(map,levels=c("ctrl","mut","delta"),labels=c("Control","Mutant","Mutant − control")),
     band=factor(regime,levels=c("shortcis","longcis"),labels=c("75 kb to <1 Mb","≥3 Mb")),
     limit=ifelse(map=="delta",ifelse(regime=="longcis",.1,.2),.4))]
plot_values[, color := pmax(-1,pmin(1,score/limit))]
write_precise(plot_values,file.path(folder,"map_plot.tsv.gz"))
heat <- ggplot(plot_values,aes(column,row,fill=color)) +
    geom_raster() + coord_equal() + facet_grid(band~display) +
    scale_x_continuous(breaks=c(1,10,20,30,40),expand=c(0,0)) +
    scale_y_continuous(breaks=c(1,10,20,30,40),expand=c(0,0)) +
    scale_fill_gradientn(colors=ramp,limits=c(-1,1),na.value="#dddedf",
             breaks=c(-1,0,1),labels=c("Lower limit","0","Upper limit")) +
    labs(title="Adult H3K27me3 contacts by control signal rank",
       subtitle="Both axes run from low to high. Cells show log₂ observed / expected or the difference in log₂ ratios.",
       x="Partner quantile",y="Focal quantile",
       caption="Color limits are ±0.4 for either genotype, ±0.2 for the short-range change and ±0.1 for the long-range change.") +
    axis_theme + theme(strip.text=element_text(face="bold",color=ink),
                    legend.key.width=grid::unit(1.7,"cm"),legend.key.height=grid::unit(.32,"cm"))
ggsave(file.path(figures,"saddle_maps.pdf"),heat,width=9.3,height=7.1,device=grDevices::cairo_pdf)
cat("Saved contact_scores.pdf and saddle_maps.pdf in",figures,"\n")
