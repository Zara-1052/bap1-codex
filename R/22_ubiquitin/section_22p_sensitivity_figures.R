# 22_ubiquitin/section_22p_sensitivity_figures.R
# Which parts of the domain-versus-quiet comparison depend on proximity,
# transcription, filtering or reference choice?
# Unit: one date-specific log2 ratio and the mean over available dates.
# Inputs: 22j–l date tables. Outputs: tables/sensitivity/plot_*.tsv and
# figures/{distance_profile,expression_tiers,me3_minus_quiet_sensitivity}.pdf.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22p_sensitivity_figures.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/composition_sensitivity.R")
out <- file.path(overlay_root,"sensitivity")
fig <- ub_figures
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
distance <- fread(file.path(out,"distance_date_effects.tsv"))
assays <- fread(file.path(out,"filters_date_effects.tsv"))
flanks <- fread(file.path(out,"flank_date_effects.tsv"))
references <- fread(file.path(out,"fullmm10_date_effects.tsv"))
matched <- fread(file.path(out,"matched_date_effects.tsv"))
expression <- fread(file.path(out,"expression_date_effects.tsv"))
palette <- c("#1e6d91","#ac5937")
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
         legend.position="bottom",strip.text=element_text(face="bold"),plot.title=element_text(face="bold"))
axis_labels <- c("Peak","0–0.5","0.5–1","1–2","2–5","5–10","10–20","20–50","50–100",
                 "100–200","200–500",">500")
distance_style <- theme(axis.text.x=element_text(angle=42,hjust=1),panel.grid.major.x=element_blank())
zero <- geom_hline(yintercept=0,linetype=3,colour="grey45")

# 22p.1  Use the two separately defined genic and intergenic populations ----
profile <- distance[gene_set %in% c("genic","intergenic") &
                    exclusion %in% c("all_readable","quiet_only_no_diffbind")]
profile[,distance:=factor(distance,levels=distance_levels,labels=axis_labels)]
profile[,series:=ifelse(exclusion=="all_readable","All readable bins","Quiet, outside all ub peaks")]
profile[,location:=ifelse(gene_set=="genic","Inside gene spans","Outside gene spans")]
profile[,mean_effect:=mean(log2_mut_ctrl),by=.(distance,series,location)]
write_precise(profile,file.path(out,"plot_distance.tsv"))
usable <- profile[is.finite(log2_mut_ctrl)]
p <- ggplot(usable,aes(distance,log2_mut_ctrl,colour=series,group=series)) + zero +
  geom_point(size=1.5,alpha=.45) + geom_line(aes(y=mean_effect),linewidth=.7) +
  geom_point(aes(y=mean_effect),size=2.2) + facet_wrap(~location) +
  scale_colour_manual(values=palette,name=NULL) +
  labs(title="Adult H2AK119ub share changes with distance from control acetylation",
       subtitle="Small points are collection dates. Lines show their means.",
       y="Log₂ mutant / control share",x="Distance to the nearest control H3K27ac peak (kb)") +
  style + distance_style
ggsave(file.path(fig,"distance_profile.pdf"),p,device=cairo_pdf,width=11,height=4.8)

# 22p.2  Separate technical choices from the choice of comparator ----
settings <- c(q30_dedup="MAPQ ≥30, collapsed",q30_all="All MAPQ ≥30",q1_dedup="MAPQ ≥1",
              q42_dedup="MAPQ ≥42",q30_dedup_lt150="<150 bp",q30_dedup_150to300="150–300 bp",
              flank_2000bp="2 kb flanks",flank_20000bp="20 kb flanks",
              lab_map__lab_labels="Lab index, 3 pairs",full_map__full_labels="Full mm10, 3 pairs")
filters <- rbind(assays,flanks,references)[group=="me3_only_minus_quiet" & setting %in% names(settings)]
filters[, mean_effect:=mean(log2_mut_ctrl),by=setting]
write_precise(filters,file.path(out,"plot_filters.tsv"))
filters[,label:=factor(setting,levels=rev(names(settings)),labels=rev(unname(settings)))]
left <- ggplot(filters,aes(log2_mut_ctrl,label)) + geom_vline(xintercept=0,linetype=3) +
  geom_point(colour=palette[1],alpha=.5,size=1.6) +
  geom_point(aes(x=mean_effect),colour=palette[1],size=3.2) +
  labs(title="Read and reference choices",x="Domains − quiet in log₂ share change",y=NULL) +
  style + theme(panel.grid.major.y=element_blank())

strata <- matched[setting %in% c("by_distance_quiet","by_distance_me3_only") & group %in% distance_levels[6:12]]
strata[,distance:=factor(group,levels=distance_levels[6:12],labels=axis_labels[6:12])]
strata[,class:=ifelse(setting=="by_distance_quiet","Quiet","H3K27me3 domains")]
strata[,mean_effect:=mean(log2_mut_ctrl),by=.(setting,group)]
write_precise(strata,file.path(out,"plot_matched_distance.tsv"))
right <- ggplot(strata,aes(distance,log2_mut_ctrl,colour=class,group=class)) + zero +
  geom_point(alpha=.4,size=1.3) + geom_point(aes(y=mean_effect),size=2.1) +
  geom_line(aes(y=mean_effect),linewidth=.75) +
  scale_colour_manual(values=palette,name=NULL) +
  labs(title="Equal-distance comparison",x="Distance from H3K27ac (kb)",y="Log₂ mutant / control share") +
  style + distance_style
comparison <- (left + right) + plot_annotation(title="H2AK119ub at domains and in quiet chromatin",
             caption="Small dots are collection dates and larger dots are means. The last two settings use the same three remapped pairs.")
ggsave(file.path(fig,"me3_minus_quiet_sensitivity.pdf"),comparison,width=11.5,height=5.7,device=cairo_pdf)

# 22p.3  Compare quiet genic bins before and after distance standardization ----
order <- c("quiet_intergenic","quiet_genic_unmatched","quiet_genic_filtered","quiet_genic_T1_low",
           "quiet_genic_T2_mid","quiet_genic_T3_top")
before <- expression[setting=="tierN" & group %in% order]
after <- matched[setting=="expression_std_dac_tierN" & group %in% paste0(order,"_std")]
after[,group:=sub("_std$","",group)]
tiers <- rbind(before,after)
tiers[,level:=factor(group,levels=order,labels=c("Intergenic","No match","Filtered","Low","Middle","High"))]
tiers[,model:=ifelse(setting=="tierN","Unadjusted","Same distance distribution")]
tiers[,mean_effect:=mean(log2_mut_ctrl),by=.(group,model)]
write_precise(tiers,file.path(out,"plot_expression.tsv"))
dodge <- position_dodge(width=.45)
p <- ggplot(tiers,aes(level,log2_mut_ctrl,colour=model,group=model)) + zero +
  geom_point(position=dodge,size=1.8,alpha=.5) +
  geom_point(aes(y=mean_effect),position=dodge,size=3.6) +
  scale_colour_manual(values=palette,name=NULL) +
  labs(title="H2AK119ub share in quiet gene bodies",
       subtitle="Low to high denotes adult control RNA tertile among modeled genes.",
       x="RNA category of the overlapping gene",y="Log₂ mutant / control share") + style
ggsave(file.path(fig,"expression_tiers.pdf"),p,width=8.6,height=4.9,device=cairo_pdf)
cat("Saved three sensitivity figures in",fig,"\n")
