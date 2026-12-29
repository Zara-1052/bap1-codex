# 39_trans/section_39v3_focal_window.R
# Is the focal contact the central pixel or the mean over nine pixels?
# Unit  a pooled trans map for one mark, age and minimum signal percentile
# Inputs  39v2 mean observed-to-expected contact ratios by offset
# Outputs  39_trans/tables/saddle/{focus.tsv,focus_versions.tsv,focus_plot.tsv}
#          and 39_trans/figures/focal_breadth.pdf
# Working directory  research/R. Rscript 39_trans/section_39v3_focal_window.R

source("39_trans/saddle_inputs.R")
suppressPackageStartupMessages(library(ggplot2))
source("34_regional/figure_values.R")
values <- rbindlist(lapply(samples$id,function(name) fread(file.path(folder,paste0(name,"_pileups.tsv")))))

# 39v3.1  Compute both definitions at every eligible breadth --------------
# The original control mark gallery used the center 3 by 3 average.
# The Figure 6C script uses a single pixel even though its opening note
# still describes a nine-pixel mean. Both omit the inner 7 by 7 from
# the surround calculation.
values[, `:=`(center = row==0L & column==0L,
             inside = abs(row)<=1L & abs(column)<=1L,
             surround = abs(row)>3L | abs(column)>3L)]
means <- values[, .(focal_oe=mean_oe[center],original_oe=mean(mean_oe[inside]),
               surround_oe=mean(mean_oe[surround]),available=min(pairs)),
               by=.(tp,mark,toppct,n_anchors,cond)]
wide <- dcast(means,tp+mark+toppct+n_anchors~cond,value.var=c("focal_oe","original_oe","surround_oe","available"))
wide[, `:=`(focal_log2=log2(focal_oe_mut/focal_oe_ctrl),
           original_log2=log2(original_oe_mut/original_oe_ctrl),
           surround_log2=log2(surround_oe_mut/surround_oe_ctrl))]
wide[, `:=`(delta=focal_log2-original_log2,changed_sign=sign(focal_log2)!=sign(original_log2))]
print(wide[mark=="K119ub",.(tp,toppct,n_anchors,original_log2,focal_log2,surround_log2)])
print(wide[changed_sign==TRUE])
write_precise(means,file.path(folder,"focus.tsv"))
write_precise(wide,file.path(folder,"focus_versions.tsv"))

# 39v3.2  Keep the interpretation beside the three plotted summaries -----
# Positive means a larger relative mutant contact signal. Each larger
# set contains the earlier selected positions and adds weaker sites.
points <- melt(wide,id.vars=c("tp","mark","toppct","n_anchors"),
               measure.vars=c("focal_log2","original_log2","surround_log2"),
               variable.name="region",value.name="effect")
points[, region := factor(region,levels=c("focal_log2","original_log2","surround_log2"),
                           labels=c("Central pixel","Central 3 × 3","Surround"))]
points[, group := factor(mark,levels=c("K119ub","K27me3","RING1B"),labels=c("H2AK119ub","H3K27me3","RING1B"))]
write_precise(points,file.path(folder,"focus_plot.tsv"))
p <- ggplot(points,aes(toppct,effect,color=region,shape=region,group=region)) +
     geom_hline(yintercept=0,linewidth=.35,color="grey58") +
     geom_line(linewidth=.55) + geom_point(size=2.2) +
     facet_grid(tp~group) + scale_x_log10(breaks=c(.1,.5,2,5,20),labels=c("0.1","0.5","2","5","20")) +
     scale_color_manual(values=c(blue,rust,green)) +
     labs(x="Top fraction of ranked control bins (%)",y="Trans O/E   log₂(mutant / control)",
          title="Contact loss is concentrated at particularly strong sites",
          subtitle="Centers are at least 1 Mb apart. The surround excludes the central 7 × 7 pixels.",
          caption="RING1B was available only for adult cerebellum. No early values were imputed.") +
     axis_theme + theme(strip.text=element_text(face="bold",color=ink))
path <- "39_trans/figures/focal_breadth.pdf"
dir.create(dirname(path),showWarnings=FALSE)
ggsave(path,p,width=9.4,height=5.8,device=grDevices::cairo_pdf)
cat("Saved",path,"\n")
