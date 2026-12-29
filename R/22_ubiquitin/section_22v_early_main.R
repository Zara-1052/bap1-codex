# 22_ubiquitin/section_22v_early_main.R
# Why did the comparator row and the activity curve change across drafts?
# Historical figures. Open 22r for the closing version.
# Unit: a date, a held-out split, an ESC pair or a control-signal decile.
# Inputs: 22r plot measurements, 22f,h historical tables, 25h adult
# H2AK119ub diagnostic, 28h local domain aggregates.
# Outputs: three plots and tables under historical/main_drafts, including
# a separate correction of the first draft's local-neighborhood mean.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22v_early_main.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
tables <- "22_ubiquitin/tables"
out <- file.path(tables,"historical/main_drafts")
fig <- "22_ubiquitin/figures/historical/main_drafts"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
panel <- function(name) fread(file.path(tables,"main_figure",paste0(name,".tsv")))
temporal <- fread(file.path(tables,"historical/temporal/level_strata.tsv"))
compartment <- fread(file.path(tables,"historical/compartment/matched_contrasts.tsv"))
effects <- fread("25_assays/tables/pairs/key_numbers.tsv")
local <- fread("28_specificity/tables/local/sensitivity/aggregate_domains.tsv")
revised <- fread("28_specificity/tables/corrected/sensitivity/aggregate_domains.tsv")
blue <- "#1F6E92"
orange <- "#BD532C"
teal <- "#13785A"
style <- theme_minimal(base_size=10.5)+theme(plot.title=element_text(face="bold",size=11.5),
  plot.subtitle=element_text(size=9),legend.position="bottom",legend.title=element_blank(),
  panel.grid.minor=element_blank(),legend.margin=margin(2,2,2,2),axis.text=element_text(colour="#233848"))

# 22v.1  Reconstruct the first local comparator, then correct only its mean ----
# The first plot supplied three numbers directly in the script. The caption
# describes a date mean. Read the four 28h date aggregates at ±250 kb so
# that both the original dot and the effect of recomputing it remain visible.
values <- local[ref=="local250" & subset=="all",.(date,n,aggregate)]
later <- revised[ref=="local250" & subset=="all",.(date,n,aggregate)]
dates <- merge(values,later,by="date",suffixes=c("_then","_revised"),all=TRUE)
stopifnot(nrow(dates)==4L,all(dates$n_then==dates$n_revised))
print(dates)
summarize_local <- function(x) c(left=min(x),value=mean(x),right=max(x))
printed <- c(left=.08,value=.12,right=.16)
measured <- summarize_local(dates$aggregate_then)
second_mask <- summarize_local(dates$aggregate_revised)
local_effect <- data.table(statistic=c("minimum","mean","maximum"),first_draft=printed,
  same_domains=measured,change=measured-printed,revised_mask=second_mask)
print(local_effect)
write_precise(dates,file.path(out,"local_dates.tsv"))
write_precise(local_effect,file.path(out,"local_mean_correction.tsv"))

# 22v.2  Distinguish three questions about quiet DNA ----
# The first draft used a local comparison. The next draft used a model
# treating all quiet signal as background. The closing figure left out
# both rows and changed the range for the equal-density comparison.
diagnostic <- effects[assay=="H2AK119ub_adult_reference" & route=="pairs" &
                      quantity=="adj_me3_only" & release=="reported" & cohort=="all"]
stopifnot(nrow(diagnostic)==1L,diagnostic$n_units==6L)
# This draft read the four significant digits of the earlier 25h table.
background <- as.numeric(sprintf("%.4g",c(diagnostic$min,diagnostic$mean,diagnostic$max)))
extra <- data.table(version=c("first","mean_corrected","second"),
   label=c("Local quiet, ±250 kb","Local quiet, ±250 kb","Quiet as background"),
   y=2L,left=c(printed[1],printed[1],background[1]),
   value=c(printed[2],measured[2],background[2]),right=c(printed[3],printed[3],background[3]))
direct <- panel("domain_dates")
direct[,y:=y+1L]
direct_means <- direct[,.(value=mean(value)),by=.(label,y)]
matched <- compartment[mark=="ub" & age=="adult" & focal=="me3_only" &
   pc %in% c("A(q3-4)","B(q0-1)"),.(label=ifelse(pc=="A(q3-4)","PC1 and distance A","PC1 and distance B"),
      y=ifelse(pc=="A(q3-4)",5L,4L),left=min,value=mean,right=max)]
old_density <- panel("density_versions")[version=="historical",.(label,y=y+1L,left,value,right)]
intervals <- rbind(matched,old_density)
esc <- panel("esc_pairs")
esc[,first:=c(-.427,-.452)[match(pair,c("rep1","rep2"))]]
esc[,second:=value]
esc[,mean_corrected:=first]
stopifnot(all(round(esc$second,3L)==esc$first))
write_precise(extra,file.path(out,"changed_row.tsv"))
write_precise(direct,file.path(out,"domain_dates.tsv"))
write_precise(direct_means,file.path(out,"domain_means.tsv"))
write_precise(intervals,file.path(out,"matched.tsv"))
write_precise(esc,file.path(out,"esc_pair_values.tsv"))

# 22v.3  Separate reuse of H3K27ac controls from changing the comparator ----
# The first plot reused control libraries in the rank and the readout.
# The second took one date to rank and the other dates to estimate the ac
# change. Both use the same eligible adult control elements.
initial <- temporal[stratifier=="ctrl_ac_level",.(ub=mean(ub_eff_heldout),ac=mean(ac_eff)),by=q]
early <- melt(initial,id.vars="q",variable.name="mark",variable.factor=FALSE)
early[,decile:=q+1L]
later <- panel("activity")
activity <- merge(early,later,by=c("q","decile","mark"),all=TRUE,suffixes=c("_first","_second"))
stopifnot(nrow(activity)==20L,all(complete.cases(activity)))
activity[,change:=value_second-value_first]
print(activity[decile %in% c(1L,10L)])
write_precise(activity,file.path(out,"activity.tsv"))

# 22v.4  The scale and distance panels did not change their measurements ----
# Their complete plotted data are in tables/main_figure. The x values
# in panel B omit the in-peak class and keep all eleven outside bands.
scale <- panel("scale_points")
bars <- panel("scale_means")
profile <- panel("distance_points")
means <- panel("distance_means")
a <- ggplot(scale,aes(value,y,colour=scale))+
  geom_vline(xintercept=0,colour="grey50")+geom_point(alpha=.52)+
  geom_segment(data=bars,aes(xend=value,y=y-.12,yend=y+.12),linewidth=1.1)+
  scale_y_continuous(breaks=1:6,labels=c("H3K27me3 only","Quiet genic","Quiet intergenic",
                                          "Peak flanks","Other ub peaks","Control active sites"))+
  scale_colour_manual(values=c(share_scale=blue,lab_scale=orange),breaks=c("share_scale","lab_scale"),
                      labels=c("Library share","Lab percentile scale"))+
  labs(title="A   The choice of scale shifts all classes",x="H2AK119ub log₂ mutant / control",y=NULL)+style
b <- ggplot(profile,aes(position,log2_mut_ctrl,colour=gene_set))+
  geom_hline(yintercept=0,colour="grey50")+geom_point(alpha=.45,size=1.5)+
  geom_line(data=means,aes(y=effect),linewidth=.8)+
  scale_colour_manual(values=c(intergenic=blue,genic=orange),breaks=c("intergenic","genic"),
                      labels=c("Intergenic","Inside gene spans"))+
  scale_x_continuous(breaks=1:11,labels=sub("kb$","",unique(profile[order(position),distance])))+
  labs(title="B   Change with distance from control H3K27ac",
       subtitle="Excludes control me3 sites and DiffBind ub gains and losses.",
       x="Distance from peak (kb)",y="Log₂ share change")+style+
  theme(axis.text.x=element_text(angle=41,hjust=1))

# 22v.5  Change one quantity in the first draft and keep the revision apart ----
titles <- c(first="First draft with the original +0.12 local dot",
           mean_corrected="First draft with the four-date mean in the local comparison",
           second="Second draft with the signal-fraction comparison")
for (revision in names(titles)) {
  specific <- extra[version==revision,!"version"]
  estimates <- rbind(intervals,specific)
  controls <- copy(esc)
  controls[,estimate:=get(revision)]
  curve <- copy(activity)
  curve[,effect:=if (revision=="second") value_second else value_first]
  labels <- c("ESC reference",specific$label,"Equal control density","PC1 and distance B",
              "PC1 and distance A","Quiet gene bodies","Quiet intergenic","All quiet chromatin")
  cplot <- ggplot(direct,aes(value,y))+geom_vline(xintercept=0,colour="grey50")+
    geom_point(colour=blue,alpha=.7)+
    geom_segment(data=direct_means,aes(xend=value,y=y-.16,yend=y+.16),colour=blue,linewidth=1.1)+
    geom_segment(data=estimates,aes(x=left,xend=right,yend=y),colour=teal,linewidth=.8)+
    geom_point(data=estimates,colour=teal,size=2.2)+
    geom_point(data=controls,aes(x=estimate),colour="grey35",shape=18,size=2.8)+
    scale_y_continuous(breaks=1:8,labels=labels)+
    labs(title="C   Changing the comparator",x="Domain minus comparator (log₂ share change)",y=NULL)+
    style+theme(panel.grid.major.y=element_blank())
  d <- ggplot(curve,aes(decile,effect,colour=mark))+geom_hline(yintercept=0,colour="grey50")+
    geom_line(linewidth=.8)+geom_point(size=2)+scale_x_continuous(breaks=1:10)+
    scale_colour_manual(values=c(ac=orange,ub=blue),breaks=c("ub","ac"),labels=c("H2AK119ub","H3K27ac"))+
    labs(title="D   Changes by control activity",
         subtitle=if (revision=="second") "Ranks on one date, ac effects on the remaining dates." else
             "H3K27ac controls contribute to both ranks and effects.",
         x="H3K27ac decile (1 = lowest)",y="Log₂ share change")+style
  figure <- (a+b)/(cplot+d)+plot_annotation(title=unname(titles[revision]),
    caption="Historical H2AK119ub comparison. Panel C shows dates, matched estimates with ranges, and two ESC reference pairs.",
    theme=theme(plot.title=element_text(size=16,face="bold")))
  path <- file.path(fig,paste0(revision,".pdf"))
  ggsave(path,figure,width=12.5,height=8.8,device=cairo_pdf)
  cat("Saved",path,"\n")
}
