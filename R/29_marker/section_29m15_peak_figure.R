# 29_marker/section_29m15_peak_figure.R
# Why do H3K27ac peaks and average signal tell different stories?
# Unit    One ratio comparing an H3K27me1 gain region to another measured
#         region, with 95% intervals from resampling autosomes.
# Inputs  29m06 whole-region peak frequencies, 29m11 positional frequencies,
#         29m13 H3K27ac density for the measured and omitted populations.
# Outputs 29_marker/figures/marker_context.pdf and three plot tables.
# From research/R in cleave run
# Rscript 29_marker/section_29m15_peak_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
tables <- "29_marker/tables"
out <- "29_marker/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
peaks <- fread(file.path(tables,"marker_checked_calls_rates.tsv"))
positions <- fread(file.path(tables,"marker_parts_initial_coverage.tsv"))
density <- fread(file.path(tables,"marker_mass_initial_contrasts.tsv"))
marks <- c(adult="H3K27me3",ac="H3K27ac",ub="H2AK119ub")
colors <- c("#166280","#B34C1A")

# 29m15.1  Compare the raw frequency with the adjusted frequency ----
# A ratio of one indicates equal probabilities of at least one peak.
# Log spacing puts reciprocal relative frequencies equally far from one.
whole <- peaks[first=="gain" & other=="other" & population=="all" &
               method %in% c("raw","context") & measure %in% paste0("same_",names(marks),"_mut_any")]
whole[,mark:=sub("_mut_any$","",sub("^same_","",measure))]
whole[,antibody:=factor(marks[mark],levels=rev(marks))]
whole[,panel:=factor(method,levels=c("raw","context"),labels=c("Unadjusted","Context matched"))]
write_precise(whole,file.path(out,"whole_peaks.tsv"))

# 29m15.2  Compare the two measured positions using identical arm weights ----
paired <- positions[first=="gain" & other=="other" & match=="position" & group=="mut" &
                    area %in% c("promoter","interior")]
paired[,antibody:=factor(marks[mark],levels=rev(marks))]
paired[,panel:=factor(area,levels=c("promoter","interior"),labels=c("Near a start","Interior"))]
write_precise(paired,file.path(out,"positional_peaks.tsv"))
stopifnot(nrow(whole)==6L,nrow(paired)==6L)
points <- position_dodge(width=.55)
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
  panel.grid.major.y=element_blank(),legend.position="bottom",legend.justification="left",
  legend.title=element_blank(),plot.title.position="plot",plot.title=element_text(face="bold",size=13),
  plot.subtitle=element_text(size=10,color="#414954",margin=margin(b=6)),
  axis.title.y=element_blank(),axis.text=element_text(color="#233346"),
  axis.title.x=element_text(size=10),plot.margin=margin(9,14,6,9))
p1 <- ggplot(whole,aes(ratio,antibody,color=panel))+
  geom_vline(xintercept=1,color="grey60",linetype=2)+
  geom_errorbar(aes(xmin=ratio_low,xmax=ratio_high),width=.13,position=points,linewidth=.8)+
  geom_point(position=points,size=2.6)+
  scale_color_manual(values=colors)+
  scale_x_log10(limits=c(.15,1.65),breaks=c(.2,.3,.5,1,1.5))+
  labs(title="A   Any peak in the whole region",
       subtitle="441 gains before matching and 440 after matching",
       x="Relative peak frequency in mutants")+style
p2 <- ggplot(paired,aes(rr,antibody,color=panel))+
  geom_vline(xintercept=1,color="grey60",linetype=2)+
  geom_errorbar(aes(xmin=rr_lo,xmax=rr_hi),width=.13,position=points,linewidth=.8)+
  geom_point(position=points,size=2.6)+
  scale_color_manual(values=colors)+
  scale_x_log10(limits=c(.15,1.65),breaks=c(.2,.3,.5,1,1.5))+
  labs(title="B   Near a start or in the interior",
       subtitle="370 gains vs 12,014 regions matched on both lengths",
       x="Relative peak frequency in mutants")+style

# 29m15.3  Show where per-region density changes with eligibility ----
# These are unweighted log2 ratios after averaging genotype densities.
# The omitted intervals have no comparable interior measurement.
signal <- density[mark=="ac" & condition=="mut" & tail=="gain" & area=="whole" &
                  population %in% c("all","eligible","missing")]
labels <- c(all="All gains",eligible="Both parts ≥1 kb",missing="Omitted gains")
signal[,group:=paste0(labels[population],"  (",n_first," vs ",n_other,")")]
signal[,group:=factor(group,levels=rev(unique(group[match(names(labels),population)])))]
signal[,sensitivity:=factor(method,levels=c("density","capped"),labels=c("Observed","Capped at pooled 95th percentile"))]
write_precise(signal,file.path(out,"density_by_eligibility.tsv"))
p3 <- ggplot(signal,aes(ratio,group,color=sensitivity))+
  geom_vline(xintercept=0,color="grey60",linetype=2)+
  geom_errorbar(aes(xmin=lo,xmax=hi),width=.13,position=points,linewidth=.8)+
  geom_point(position=points,size=2.6)+
  scale_color_manual(values=colors)+
  labs(title="C   Shorter regions contribute disproportionately to H3K27ac density",
       subtitle="Full spans, averaged over the five mutant libraries before comparing regions",
       x="Log₂ ratio of mean H3K27ac densities")+style
figure <- ((p1 | p2) / patchwork::free(p3,side="l"))+plot_layout(heights=c(1,.94))+
  plot_annotation(title="Other histone marks at regions gaining H3K27me1",
    subtitle="Each ratio compares gains with regions outside both differential tails. Bars show 95% chromosome intervals.",
    theme=theme(plot.title=element_text(face="bold",size=17),plot.subtitle=element_text(size=11),
                plot.margin=margin(12,18,10,18)))
ggsave(file.path(out,"marker_context.pdf"),figure,width=11.6,height=7.2,device=cairo_pdf)
print(signal[,.(group,method,ratio,lo,hi)])
cat("Saved three plot tables and marker_context.pdf in",out,"\n")
