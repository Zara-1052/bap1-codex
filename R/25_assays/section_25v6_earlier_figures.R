# 25_assays/section_25v6_earlier_figures.R
# Why did some adjusted points disappear or lose their mean bar?
# Historical figures. Open 25r for the selected RING1B preparations.
# Unit: a numbered pair and a region class, before and after scaling.
# Inputs: 25f–g ratios, 25v4 cohorts and 25v5 unmasked pair values.
# Outputs: tables/revisions/first_reports/ plot data and two PDFs
# under figures/historical, including the first four-assay design.
# Working directory: research/R
# Rscript 25_assays/section_25v6_earlier_figures.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("25_assays/excess_share.R")
source("shared/precision.R")
root <- "25_assays/tables"
out <- file.path(root,"revisions/first_reports")
fig <- "25_assays/figures/historical"
dir.create(fig,showWarnings=FALSE,recursive=TRUE)
coverage <- fread(file.path(out,"pair_coverage.tsv"))
initial <- fread(file.path(out,"first_diagnostic.tsv"))
units <- fread(file.path(root,"share/unit_effects.tsv"))
ratios <- fread(file.path(out,"all_pairs.tsv"))[route=="pairs"]
flags <- fread(file.path(out,"flag_changes.tsv"))[unit_type=="pair"]
reference <- "H2AK119ub_adult_reference"
classes <- c(quiet_inter="Quiet intergenic",quiet_genic="Quiet genic",flank="Flank",
             ub_other="Other ub",active="Active",bivalent="Bivalent",me3_only="H3K27me3 only",
             ov_up="ub gain",ov_down="ub loss",hox="Hox")
panels <- c(H2AK119ub_adult_reference="Adult H2AK119ub\n6 pairs",
            H2AK119ub_P12="P12 H2AK119ub\n4 pairs",RING1B_adult="Adult RING1B\n4 pairs",
            H3K27me3_adult="Adult H3K27me3\n4 pairs",H3K27me3_P12="P12 H3K27me3\n4 pairs")
ids <- c("assay","unit")

# 25v6.1  The first plotting script read the unit and diagnostic tables ----
# The paired P12 H2AK119ub results existed. Their diagnostic was absent
# from the earlier file, leaving the lower panel empty. Preserve all
# missing slots even though the drawing code skipped them.
groups <- names(classes)[1:9]
selection <- coverage[early_pairs==TRUE,..ids]
raw <- units[definition=="historical" & unit_type=="pair" &
             route=="pairs" & dedup=="unique",c(ids,groups),with=FALSE]
raw <- merge(selection,raw,by=ids,all.x=TRUE)
raw[assay!=reference,(groups):=lapply(.SD,reported,6L),.SDcols=groups]
adjusted <- paste0("adj_",groups)
early <- initial[unit_type=="pair",c(ids,adjusted),with=FALSE]
early[,assay:=sub("[|]pairs$","",assay)]
early <- displayed(early,adjusted,5L)
first <- merge(raw,early,by=ids,all.x=TRUE)
first_points <- melt(first,id.vars=ids,measure.vars=c(groups,adjusted),
                     variable.name="quantity",variable.factor=FALSE)
first_points[,scale:=ifelse(startsWith(quantity,"adj_"),"adjusted","raw")]
first_points[,region:=sub("^adj_","",quantity)]
first_points[,position:=match(region,groups)-1L]
first_points[,show_bar:=TRUE]
first_points[,shown:=is.finite(value)]
setorder(first_points,assay,quantity,unit)
first_points[shown==TRUE,x:=position+seq(-.12,.12,length.out=.N),by=.(assay,quantity)]
print(first_points[,.(total=.N,plotted=sum(shown)),by=.(assay,scale)])

# 25v6.2  Later, the pairs table supplied Hox and the estimates for every assay ----
# This plot used a hollow point for the entire adjusted class if any
# corresponding control was below 1.5 times the territory fraction. It
# checked both counting routes, even where only the paired points appear.
# The later 25r report also blanks individual unsupported ratios.
top <- names(classes)
bottom <- top[4:10]
quantities <- c(top,paste0("adj_",bottom))
estimates <- displayed(ratios,quantities,5L)
second_points <- melt(estimates,id.vars=ids,measure.vars=quantities,
                      variable.name="quantity",variable.factor=FALSE)
second_points[,scale:=ifelse(startsWith(quantity,"adj_"),"adjusted","raw")]
second_points[,region:=sub("^adj_","",quantity)]
second_points[,position:=match(region,top)-1L-ifelse(scale=="raw",0L,3L)]
flags[,assay:=sub("[|].*","",assay)]
uncertain <- flags[class %in% top[4:9],.(show_bar=!any(later_flag)),by=.(assay,region=class)]
uncertain[,scale:="adjusted"]
second_points <- merge(second_points,uncertain,by=c("assay","region","scale"),all.x=TRUE)
second_points[is.na(show_bar),show_bar:=TRUE]
second_points[,shown:=is.finite(value)]
setorder(second_points,assay,quantity,unit)
second_points[shown==TRUE,x:=position+if (.N>1L) seq(-.13,.13,length.out=.N) else 0,by=.(assay,quantity)]
second_points[,outside:=ifelse(scale=="raw",value< -1.35 | value>1.15,value< -1.5 | value>1.8)]
print(second_points[,.(plotted=sum(shown),hollow=sum(shown & !show_bar),clipped=sum(outside,na.rm=TRUE)),by=scale])
first_points[,outside:=FALSE]
points <- rbindlist(list(design=first_points,unmasked=second_points),idcol="version",use.names=TRUE)
means <- points[shown & show_bar,.(estimate=mean(value),n=.N),by=.(version,assay,scale,region,position)]
write_precise(points,file.path(out,"earlier_plot_points.tsv"))
write_precise(means,file.path(out,"earlier_plot_means.tsv"))

# 25v6.3  Isolate the later removal of finite but unstable point estimates ----
# Keep the four RING1B pairs pooled on both sides. The group bar rule
# is separate from whether a numerical point is available in the file.
updated <- fread(file.path(root,"plots/class_points.tsv"))[version=="pooled"]
present <- updated[,.(assay,unit,quantity,value,shown)]
changes <- merge(second_points,present,by=c("assay","unit","quantity"),all=TRUE,
                 suffixes=c("_earlier","_later"))
changes[,omitted:=shown_earlier & !shown_later]
print(changes[omitted==TRUE,.N,by=.(assay,quantity)])
write_precise(changes,file.path(out,"earlier_plot_changes.tsv"))

# 25v6.4  Draw both historical versions with their own display scales ----
draw_scale <- function(edition,axis,fields) {
  data <- points[version==edition & scale==axis]
  bars <- means[version==edition & scale==axis]
  available <- names(panels)[names(panels) %in% data$assay]
  named <- function(x) factor(x,levels=available,labels=panels[available])
  data[,panel:=named(assay)]
  bars[,panel:=named(assay)]
  chart <- ggplot(data,aes(x,value))+geom_hline(yintercept=0,colour="grey60",linewidth=.35)+
    geom_point(data=data[shown==TRUE],aes(shape=show_bar,colour=show_bar),size=1.7)+
    geom_segment(data=bars,aes(x=position-.28,xend=position+.28,y=estimate,yend=estimate),
                 inherit.aes=FALSE,linewidth=.65)+
    scale_shape_manual(values=c("TRUE"=16,"FALSE"=1),guide="none")+
    scale_colour_manual(values=c("TRUE"="#206999","FALSE"="#797979"),guide="none")+
    scale_x_continuous(breaks=seq_along(fields)-1L,labels=unname(classes[fields]),
                       limits=c(-.6,length(fields)-.4))+
    facet_wrap(~panel,nrow=1L,drop=FALSE)+
    labs(x=NULL,y=if(axis=="raw") "Log₂ mutant / control share" else "Log₂ class / quiet excess ratio")+
    theme_minimal(base_size=10.5)+theme(strip.text=element_text(face="bold",size=10),
       axis.text.x=element_text(angle=58,hjust=1),panel.grid.major.x=element_blank(),
       panel.grid.minor=element_blank(),panel.spacing=grid::unit(10,"pt"))
  if (edition=="unmasked") chart <- chart + coord_cartesian(
      ylim=if (axis=="raw") c(-1.35,1.15) else c(-1.5,1.8),expand=FALSE)
  if (axis=="adjusted") chart <- chart+theme(strip.text=element_blank())
  chart
}
first_plot <- draw_scale("design","raw",groups)/draw_scale("design","adjusted",groups)+
  plot_annotation(title="Reconstructed four-assay design before Hox was added",
    subtitle="At this stage the diagnostic file had no P12 H2AK119ub rows. The lower panel is therefore empty for this assay.",
    caption="Historical calculation. All available numerical estimates entered these means, including unstable ratios.")
second_plot <- draw_scale("unmasked","raw",top)/draw_scale("unmasked","adjusted",bottom)+
  plot_annotation(title="Five assays before excluding individual low-enrichment ratios",
    subtitle="Hollow points show a class with at least one control below 1.5 times the expected territory share.",
    caption="The four RING1B pairs are pooled in this draft. See 25r for the three-pair comparison.")
ggsave(file.path(fig,"first_assay_design.pdf"),first_plot,device=cairo_pdf,width=13.6,height=7.6)
ggsave(file.path(fig,"unmasked_ratios.pdf"),second_plot,device=cairo_pdf,width=15.6,height=7.8)
cat("Saved historical point and mean tables in",out,"and figures in",fig,"\n")
