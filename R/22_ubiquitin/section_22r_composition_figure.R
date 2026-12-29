# 22_ubiquitin/section_22r_composition_figure.R
# How do normalization, distance, the comparator and activity change
# the interpretation of an H2AK119ub gain or loss?
# Unit: a collection-date log2 change, matched summary or activity decile.
# Inputs: 22e–k, 24b/j scale and density results and 27r ESC reference.
# Outputs: figures/ub_composition_main.* and tables/main_figure/ data.
# The earlier density and labeling choices are shown in figures/historical/.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22r_composition_figure.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/composition_sensitivity.R")
root <- overlay_root
out <- file.path(root,"main_figure")
fig <- ub_figures
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
dir.create(out,showWarnings=FALSE)
dir.create(file.path(fig,"historical"),showWarnings=FALSE)
blue <- "#206EAD"
orange <- "#CC5819"
green <- "#008477"
gray <- "#606979"
region <- c("active","ub_other","flank","quiet_inter","quiet_genic","me3_only")
labels <- c("Control active sites","Other control ub peaks","Within 5 kb of peaks",
            "Quiet intergenic","Quiet genic","H3K27me3 only")
dates <- fread(file.path(root,"date_effects.tsv"))[mark=="H2AK119ubLate"]
normalization <- fread("24_scale/tables/lab_scale_effects.tsv")
distance <- fread(file.path(root,"sensitivity/distance_date_effects.tsv"))
compartment <- fread("22_ubiquitin/tables/compartment/matched_contrasts.tsv")
density <- fread(file.path(peak_result_dir("24_scale"),"heldout/summary.tsv"))
esc_ref <- fread("27_esc/tables/composition/nonvector/contrasts.tsv")
deciles <- fread("22_ubiquitin/tables/temporal/figure_panelD.tsv")

# 22r.1  Compare the two scales within each date ----
# A common change in normalization moves every category of a library
# together. Adjacent categories are distinct, including the 5 kb flanks.
scale <- melt(normalization[class %in% region],id.vars=c("date","class"),
          measure.vars=c("share_scale","lab_scale"),variable.name="scale",variable.factor=FALSE)
scale[,y:=7L-match(class,region)+ifelse(scale=="share_scale",.15,-.15)]
bars <- scale[,.(value=mean(value),dates=.N),by=.(class,scale,y)]
print(normalization[class %in% region,.(offset=mean(lab_scale-share_scale)),by=class])
write_precise(scale,file.path(out,"scale_points.tsv"))
write_precise(bars,file.path(out,"scale_means.tsv"))

# 22r.2  Separate position from the quiet-bin definition ----
# The plotted series excludes control me3 bins and tested ub gains and
# losses. It retains invariant calls, control active bins and flanks.
# The first plotted band starts just outside the control ac peak.
bands <- distance_levels[-1L]
gradient <- distance[exclusion=="excl_ctrl_me3_and_diffbind_ub" &
                     gene_set %in% c("genic","intergenic") & distance %in% bands]
gradient[,position:=match(distance,bands)]
profiles <- gradient[,.(effect=mean(log2_mut_ctrl),dates=.N),by=.(gene_set,distance,position)]
stopifnot(all(profiles$dates==4L))
write_precise(gradient,file.path(out,"distance_points.tsv"))
write_precise(profiles,file.path(out,"distance_means.tsv"))

# 22r.3  Subtract different references from the domain effect ----
# The first three comparisons have four raw dates. PC1 rows summarize
# four matched dates. Density rows span four support and unit choices.
# The two ESC pairs are an external comparison with distinct classes.
comparators <- c(quiet="All unmarked",quiet_inter="Unmarked intergenic",quiet_genic="Unmarked genic")
direct <- rbindlist(lapply(names(comparators),function(name)
  dates[,.(date,label=comparators[[name]],value=me3_only-get(name))]))
direct[,y:=8L-match(label,comparators)]
direct_means <- direct[,.(value=mean(value)),by=.(label,y)]
matched <- compartment[focal=="me3_only" & mark=="ub" & age=="adult" & pc %in% c("A(q3-4)","B(q0-1)"),
      .(label=paste("Matched PC1 and distance",substr(pc,1L,1L)),y=fifelse(pc=="A(q3-4)",4L,3L),
         left=min,value=mean,right=max)]
density[,subset:=sub("me3_all vs quiet_","",comparison)]
tested <- density[scale=="midpoint" & subset %in% c("strict5","heldout_mutpeaks") &
                   n_splits==6L & decile %in% 4:7]
preferred <- tested[density=="per_readable_bp" & subset=="heldout_mutpeaks" & decile %in% 4:6]
old <- density[scale=="fragcount" & density=="per_bin" &
                 comparison=="me3_all vs quiet_strict5" & decile %in% 4:6]
stopifnot(nrow(preferred)==3L,nrow(old)==3L)
choice <- data.table(version=c("reported","historical"),label="Equal control density",y=2L,
        left=c(min(tested$diff),min(old$diff_min)),value=c(mean(preferred$diff),mean(old$diff)),
        right=c(max(tested$diff),max(old$diff_max)))
print(choice)
esc <- esc_ref[mark=="ub" & mode=="all" & mask=="esc" & contrast=="me3_only-quiet",
               .(pair,label="ESC reference",y=1L,value=estimate)]
write_precise(direct,file.path(out,"domain_dates.tsv"))
write_precise(direct_means,file.path(out,"domain_means.tsv"))
write_precise(matched,file.path(out,"compartments.tsv"))
write_precise(tested,file.path(out,"density_candidates.tsv"))
write_precise(choice,file.path(out,"density_versions.tsv"))
write_precise(esc,file.path(out,"esc_pairs.tsv"))

# 22r.4  Keep the expression-independent ac decile and held-out dates ----
elements <- fread("22_ubiquitin/tables/temporal/element_effects.tsv.gz",select=c("id","base_ok"))
activity_dates <- fread("22_ubiquitin/tables/temporal/activity_by_date.tsv")
stopifnot(!anyDuplicated(elements$id))
activity_label <- sprintf("%s elements, ranked separately on %d dates.",
         format(sum(elements$base_ok),big.mark=","),uniqueN(activity_dates$level_date))
activity <- melt(deciles,id.vars="q",measure.vars=c("ub","ac"),variable.name="mark",variable.factor=FALSE)
activity[,decile:=q+1L]
write_precise(activity,file.path(out,"activity.tsv"))

# 22r.5  Retain the same plotted measurements across archived revisions ----
# The old graphic called the distance series quiet. Include that label
# only in a visibly historical render. Panel C changed both the statistic
# and the interval shown for equal control density.
style <- theme_minimal(base_size=10.5)+theme(plot.title=element_text(face="bold",size=11.5),
       plot.subtitle=element_text(size=9,colour=gray),axis.text=element_text(colour="#243448"),
       panel.grid.minor=element_blank(),legend.position="bottom",legend.title=element_blank(),
       legend.text=element_text(size=9),legend.margin=margin(0,0,0,0),plot.margin=margin(8,13,8,10))
a <- ggplot(scale,aes(value,y,colour=scale))+geom_vline(xintercept=0,colour=gray,linewidth=.42)+
     geom_point(alpha=.65,size=1.8)+
     geom_segment(data=bars,aes(xend=value,y=y-.11,yend=y+.11),linewidth=1.15)+
     scale_y_continuous(breaks=1:6,labels=rev(labels))+
     scale_colour_manual(values=c(share_scale=blue,lab_scale=orange),
                          breaks=c("share_scale","lab_scale"),labels=c("Library share","Lab percentile scale"))+
     labs(title="A   A common shift across classes",subtitle="Points show collection dates. Ticks mark the mean.",
          y=NULL,x="Adult H2AK119ub change (log2 mutant / control)")+
     style+theme(panel.grid.major.y=element_blank())
b <- ggplot(gradient,aes(position,log2_mut_ctrl,colour=gene_set))+
     geom_hline(yintercept=0,colour=gray,linewidth=.42)+geom_point(alpha=.6,size=1.55)+
     geom_line(data=profiles,aes(y=effect),linewidth=.9)+
     scale_colour_manual(values=c(intergenic=blue,genic=orange),breaks=c("intergenic","genic"),
                         labels=c("Intergenic","Inside gene spans"))+
     scale_x_continuous(breaks=seq_along(bands),labels=sub("kb$","",bands))+
     labs(title="B   Change with distance from H3K27ac",x="Distance to nearest control H3K27ac peak (kb)",
          y="Log2 share change")+style+theme(axis.text.x=element_text(angle=40,hjust=1),panel.grid.major.x=element_blank())
d <- ggplot(activity,aes(decile,value,colour=mark))+geom_hline(yintercept=0,colour=gray,linewidth=.42)+
     geom_line(linewidth=.9)+geom_point(size=2)+scale_x_continuous(breaks=1:10)+
     scale_colour_manual(values=c(ub=blue,ac=orange),breaks=c("ub","ac"),labels=c("H2AK119ub","H3K27ac on other dates"))+
     labs(title="D   Changes by control activity",subtitle=activity_label,
          x="Control H3K27ac decile (1 = lowest)",y="Log2 share change")+
     style+theme(panel.grid.major.x=element_blank())

for (release in c("reported","historical")) {
  prior <- release=="historical"
  interval <- rbind(matched,choice[version==release,!"version"])
  axis <- c(unname(comparators),"Matched PC1 and distance A","Matched PC1 and distance B","Equal control density","ESC reference")
  if (prior) axis[c(2L,3L,7L)] <- c("Quiet intergenic","Quiet gene bodies","ESC, all quiet")
  panel_b <- b+labs(subtitle=if (prior) "Earlier label used quiet for this broader selection." else
                             "Excludes control me3 and ub gain/loss bins.\nIncludes flanks, active bins and invariant calls.")
  panel_c <- ggplot(direct,aes(value,y))+geom_vline(xintercept=0,colour=gray,linewidth=.42)+
      geom_point(colour=blue,alpha=.7,size=1.8)+
      geom_segment(data=direct_means,aes(xend=value,y=y-.15,yend=y+.15),colour=blue,linewidth=1.2)+
      geom_segment(data=interval,aes(x=left,xend=right,yend=y),colour=green,linewidth=.8)+
      geom_point(data=interval,colour=green,size=2.4)+geom_point(data=esc,colour=gray,shape=18,size=2.6)+
      scale_y_continuous(breaks=1:7,labels=rev(axis))+
      labs(title="C   Changing the comparator",subtitle=if(prior) "Density range across individual splits." else
        "Density range across supported decile means.",x="Domain minus comparator (log2 share change)",y=NULL)+
      style+theme(panel.grid.major.y=element_blank())
  title <- if(prior) "Historical density comparison before the closing review" else
                        "H2AK119ub redistribution depends on the comparison"
  figure <- (a+panel_b)/(panel_c+d)+plot_annotation(title=title,
       caption="Panel C     Blue points show dates. Green marks show matched estimates and ranges. Gray diamonds show the two ESC pairs.",
       theme=theme(plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0,size=9)))
  path <- if (prior) file.path(fig,"historical/ub_composition_main") else file.path(fig,"ub_composition_main")
  ggsave(paste0(path,".pdf"),figure,width=12.2,height=8.6)
  ggsave(paste0(path,".png"),figure,width=12.2,height=8.6,dpi=190)
  cat("Saved",path,"\n")
}
