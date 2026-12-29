# 65_methylation_panels/section_65p18_summary_figure.R
# Which changes survive broader denominators and different tie rules?
# Unit    A gene, a unique promoter or one measured adult GST peak.
# Inputs  65p04 DMRs, 65p08 all-tested states, 65p16b signal groups.
# Outputs 65_methylation_panels/tables/ figure_{profiles,bars,deciles}.tsv
#         and figures/{secondary_panels,secondary_sensitivity}.pdf.
# From research/R in cleave run
# Rscript 65_methylation_panels/section_65p18_summary_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("65_methylation_panels/panel_inputs.R")
calls <- read_panel_file("dmr_states.rds")
historical <- read_panel_file("states_all.tsv")
restored <- read_panel_file("states_bed.tsv")
signal <- read_panel_file("signal_order.tsv")
colors <- c("#257DE0","#F47230")
edges <- seq(-10,10,by=.25)
dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)

# 1. Clipping affects the displayed bins only. Keep the original gene
# mean and fraction positive for each label. Include +10 in the last bin.
profiles <- function(d,mark,selected) {
  x <- 100*d$mod_difference[!selected | d$significant]
  clipped <- pmin(max(edges),pmax(min(edges),x))
  i <- findInterval(clipped,edges,rightmost.closed=TRUE)
  counts <- tabulate(i,nbins=length(edges)-1L)
  stopifnot(sum(counts)==length(x))
  data.frame(mark,subset=if(selected) "q < 0.05" else "All tested",n=length(x),
    mean_pp=mean(x),positive_pct=100*mean(x>0),x=c(edges[1],rep(edges,each=2)[-c(1,2*length(edges))],tail(edges,1)),
    y=c(0,rep(counts,each=2),0))
}
histograms <- bind_rows(lapply(marks,function(m) {
  d <- calls[[paste0("gene_",m)]]
  bind_rows(profiles(d,mark_name[[m]],FALSE),profiles(d,mark_name[[m]],TRUE))
}))
print(distinct(histograms,mark,subset,n,mean_pp,positive_pct))
write_precise(histograms,file.path(panel_dir,"figure_profiles.tsv"))

# 2. Use all tested gene bodies or promoters in each state. The first
# display read a six-significant-digit file. Preserve its exact bar
# heights and line points separately from the unrounded values.
printed <- function(x) as.numeric(sprintf("%.6g",x))
bar_data <- function(d,version) {
  d <- filter(d,mark=="5mC",chromatin_state %in% state_order[1:2],
             startsWith(unit,"gene") | startsWith(unit,"promoter"))
  category <- ifelse(startsWith(d$unit,"gene"),"Gene body","Promoter")
  label <- paste0(category,"\n",sub("_Promoter","",d$chromatin_state),"\nn=",format(d$n_tested,big.mark=","))
  x <- seq_len(nrow(d))-1L
  height <- c(d$pct_sig_up_of_tested,d$pct_sig_down_of_tested)
  data.frame(version,label=rep(label,2),direction=rep(c("Gain","Loss"),each=nrow(d)),
      x=c(x-.2,x+.2),width=.38,height,display=if(version=="historical") printed(height) else height)
}
bars <- bind_rows(bar_data(historical,"historical"),bar_data(restored,"bed"))
rates <- signal %>% filter(window=="peak interval") %>%
  select(version,decile,n,pct_down,pct_up) %>%
  tidyr::pivot_longer(c(pct_down,pct_up),names_to="change",values_to="pct") %>%
  mutate(direction=if_else(change=="pct_down","Down","Up"),
         display=if_else(version=="input",printed(pct),pct))
write_precise(mutate(bars,label=gsub("\n"," | ",label,fixed=TRUE)),file.path(panel_dir,"figure_bars.tsv"))
write_precise(rates,file.path(panel_dir,"figure_deciles.tsv"))
print(filter(bars,version=="historical"))

# 3. Trace both distributions on the same axes for a mark. The
# subtitle reports shares increasing, not fractions called significant.
base <- theme_classic(10)+theme(panel.grid.major.y=element_line(color="grey91",linewidth=.3),
   legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=8),
   plot.title=element_text(face="bold",size=10),plot.subtitle=element_text(size=9))
histogram <- function(mark_label,panel) {
  d <- filter(histograms,mark==mark_label)
  label <- distinct(d,subset,n,mean_pp,positive_pct)
  key <- sprintf("%s (n=%s, mean %+.2f)",label$subset,format(label$n,big.mark=","),label$mean_pp)
  ggplot(d,aes(x,y,color=subset))+geom_path(linewidth=.6)+
    geom_vline(xintercept=0,linetype=2,color="grey50",linewidth=.3)+
    scale_color_manual(values=setNames(colors,label$subset),labels=setNames(key,label$subset))+
    guides(color=guide_legend(nrow=2))+
    labs(title=paste(panel,mark_label,"in gene bodies"),
       subtitle=sprintf("%.0f%% positive overall, %.0f%% among calls",label$positive_pct[1],label$positive_pct[2]),
       x="Mutant minus control (pp, clipped at ±10)",y="Genes per 0.25 pp")+base
}
mc <- histogram("5mC","A1")
hmc <- histogram("5hmC","A2")
state_plot <- function(version_id) {
  d <- filter(bars,version==version_id)
  ggplot(d,aes(x,display,fill=direction))+
    geom_col(width=.38)+geom_text(aes(label=sprintf("%.1f",display)),vjust=-.6,size=2.7)+
    scale_x_continuous(breaks=0:3,labels=unique(d$label))+
    scale_y_continuous(expand=expansion(mult=c(0,.12)))+
    scale_fill_manual(values=setNames(colors,c("Gain","Loss")))+
    labs(title="B  Significant 5mC changes by state",x=NULL,y="Share of tested units (%)",
         subtitle=if(version_id=="historical") "Original overlap coordinates" else "Converted BED reference peaks")+
    base+theme(axis.text.x=element_text(size=8))
}
gradient <- function(version_id) {
  d <- filter(rates,version==version_id)
  sub <- switch(version_id,input="Equal ranks in original file order",
                 genomic="Equal ranks with genomic tie breaks",unsplit="Equal values kept together")
  ggplot(d,aes(decile,display,color=direction))+geom_line(linewidth=.8)+geom_point(size=1.8)+
    scale_x_continuous(breaks=unique(d$decile))+
    scale_color_manual(values=setNames(colors,c("Down","Up")))+
    labs(title=paste(switch(version_id,input="C",genomic="C1",unsplit="C2"),
                     " GST calls by control H3K27me3"),subtitle=sub,
         x=if(version_id=="unsplit") "Signal group (1 = lowest)" else "Signal decile (1 = lowest)",
         y="Share of tested peaks (%)")+base
}
page <- (mc+hmc+state_plot("historical")+gradient("input"))+
   plot_layout(widths=c(1,1,1.18,1.05),nrow=1)+
   plot_annotation(title="Selection and denominators in the adult methylation panels",
      caption=sprintf("pp = percentage points. Each GST decile contains %s peaks. Calls use q or FDR below %.2f.",
                      format(rates$n[1],big.mark=","),alpha))
sensitivity <- (state_plot("bed")+gradient("genomic")+gradient("unsplit"))+
   plot_layout(nrow=1)+plot_annotation(title="Sensitivity to overlap boundaries and tied signal ranks",
      caption=sprintf("Each percentage uses the number tested within its own group. The first unsplit group contains %s peaks.",
                      format(rates$n[rates$version=="unsplit"][1],big.mark=",")))
ggsave(file.path(plot_dir,"secondary_panels.pdf"),page,width=17,height=4.7)
ggsave(file.path(plot_dir,"secondary_sensitivity.pdf"),sensitivity,width=13,height=4.7)
cat("Saved original comparison and sensitivity figures in",plot_dir,"\n")
