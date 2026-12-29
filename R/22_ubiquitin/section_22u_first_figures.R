# 22_ubiquitin/section_22u_first_figures.R
# What did the nine-distance comparison suggest about adult H2AK119ub?
# Historical analysis. Compare with the twelve-distance plots in 22p.
# Unit: a collection-date log2 mutant/control share ratio or a difference.
# Inputs: 22j–k filter and expression tables, 22t matched and distance tables.
# Outputs: historical/nine_bands plot tables and three PDF figures.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22u_first_figures.R

library(data.table)
library(ggplot2)
setDTthreads(1L)
source("shared/precision.R")
out <- "22_ubiquitin/tables/historical/nine_bands"
base <- "22_ubiquitin/tables/sensitivity"
fig <- "22_ubiquitin/figures/historical/nine_bands"
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
distance <- fread(file.path(out,"distance_date_effects.tsv"))
matched <- fread(file.path(out,"matched_date_effects.tsv"))
filters <- fread(file.path(base,"filters_date_effects.tsv"))
flanks <- fread(file.path(base,"flank_date_effects.tsv"))
references <- fread(file.path(out,"fullmm10_date_effects.tsv"))
expression <- fread(file.path(base,"expression_date_effects.tsv"))
palette <- c("#1E6986","#A84529")
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
         legend.position="bottom",legend.title=element_blank(),strip.text=element_text(face="bold"),
         plot.title=element_text(face="bold"),plot.title.position="plot")

# 22u.1  Keep the original genic and intergenic strata ----
# Outside H3K27me3 and H2AK119ub gains or losses there can still be
# active peaks and flanks. This is broader than the quiet panel in 22p.
bands <- c("in_peak","0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb","10-20kb","20-50kb",">50kb")
profiles <- distance[gene_set %in% c("intergenic","genic") &
                     exclusion %in% c("all_readable","excl_ctrl_me3_and_diffbind_ub")]
profiles[,series:=ifelse(exclusion=="all_readable","All readable bins","Exclude control me3 sites and DiffBind ub gains or losses")]
profiles[,context:=ifelse(gene_set=="genic","Inside vM25 gene spans","Outside vM25 gene spans")]
profiles[,x:=match(distance,bands)-1L+ifelse(exclusion=="all_readable",-.12,.12)]
profiles[,estimate:=mean(log2_mut_ctrl,na.rm=TRUE),by=.(distance,gene_set,exclusion)]
write_precise(profiles,file.path(out,"plot_distance.tsv"))
means <- unique(profiles[,.(context,series,x,estimate)])
gradient <- ggplot(profiles,aes(x,log2_mut_ctrl,colour=series))+
  geom_hline(yintercept=0,colour="grey50")+
  geom_point(alpha=.5,size=1.6)+geom_line(data=means,aes(y=estimate),linewidth=.8)+
  geom_point(data=means,aes(y=estimate),size=2.2)+
  facet_wrap(~factor(context,levels=c("Outside vM25 gene spans","Inside vM25 gene spans")))+
  scale_x_continuous(breaks=0:8,labels=c("Peak","0–0.5","0.5–1","1–2","2–5","5–10","10–20","20–50",">50"))+
  scale_colour_manual(values=palette)+
  labs(title="The first distance profile pooled all bins beyond 50 kb",
       subtitle="Small points show collection dates. Lines connect the mean change in each class.",
       y="H2AK119ub log₂ share change",x="Distance to nearest control H3K27ac peak (kb)")+
  style+theme(axis.text.x=element_text(angle=36,hjust=1))
ggsave(file.path(fig,"distance_profile.pdf"),gradient,width=10.6,height=4.8,device=cairo_pdf)

# 22u.2  Compare the two matched rows with ten technical choices ----
# These use four adult dates except for the alternate-reference comparison
# based on the three remapped pairs. Each large point is a date mean.
labels <- c(q30_dedup="MAPQ ≥30, collapsed",q30_all="MAPQ ≥30, duplicates retained",
            q1_dedup="MAPQ ≥1",q42_dedup="MAPQ ≥42",q30_dedup_lt150="<150 bp",
            q30_dedup_150to300="150–300 bp",flank_2000bp="2 kb flanks",
            flank_20000bp="20 kb flanks",lab_map__lab_labels="Lab index, pairs 1, 2, 6",
            full_map__full_labels="Full mm10, pairs 1, 2, 6",
            me3_vs_quiet_matched_dac="Matched on H3K27ac distance",
            me3_vs_quiet_matched_dacxgenic="Matched on distance and gene spans")
technical <- rbind(filters,flanks,references)[group=="me3_only_minus_quiet" & setting %in% names(labels)]
adjusted <- matched[group %in% c("me3_only_minus_quiet_std_dac","me3_only_minus_quiet_std_dacxgenic")]
comparisons <- rbind(technical,adjusted)
comparisons[,y:=length(labels)-match(setting,names(labels))]
comparisons[,estimate:=mean(log2_mut_ctrl),by=setting]
comparisons[,display:=sprintf("%+.3f",estimate)]
write_precise(comparisons,file.path(out,"plot_filters.tsv"))
means <- unique(comparisons[,.(setting,y,estimate,display)])
print(means[order(-y)])
variants <- ggplot(comparisons,aes(log2_mut_ctrl,y))+
  geom_vline(xintercept=0,colour="grey50")+geom_point(colour=palette[1],alpha=.52,size=1.8)+
  geom_point(data=means,aes(x=estimate),size=3.5,shape=21,fill=palette[1],colour="white")+
  geom_text(data=means,aes(x=.205,label=display),hjust=1,size=3.1)+
  scale_y_continuous(breaks=0:11,labels=rev(unname(labels)))+
  coord_cartesian(xlim=c(-.12,.21))+
  labs(title="H2AK119ub change in H3K27me3-only domains relative to quiet DNA",
       subtitle="The two matched rows use the original nine distances. Large points show means over dates.",
       x="Domain minus quiet change in log₂ library share",y=NULL)+
  style+theme(panel.grid.major.y=element_blank())
ggsave(file.path(fig,"me3_minus_quiet_sensitivity.pdf"),variants,width=9.4,height=5.4,device=cairo_pdf)

# 22u.3  Compare RNA strata on the same gene-body distance mix ----
# Intergenic DNA has no standardized estimate. The original effect and
# the weighted estimate are calculated on the same collection dates.
categories <- c("quiet_intergenic","quiet_genic_unmatched","quiet_genic_filtered",
                "quiet_genic_T1_low","quiet_genic_T2_mid","quiet_genic_T3_top")
plain <- expression[setting=="tierN" & group %in% categories]
balanced <- matched[setting=="expression_std_dac_tierN" & group %in% paste0(categories[-1],"_std")]
tiers <- rbind(plain,balanced)
tiers[,weighting:=ifelse(setting=="tierN","Original","Standardized for distance")]
tiers[,x:=match(sub("_std$","",group),categories)-1L+ifelse(setting=="tierN",-.15,.15)]
tiers[,estimate:=mean(log2_mut_ctrl),by=.(group,weighting)]
write_precise(tiers,file.path(out,"plot_expression.tsv"))
means <- unique(tiers[,.(x,weighting,estimate)])
rna <- ggplot(tiers,aes(x,log2_mut_ctrl,colour=weighting))+
  geom_hline(yintercept=0,colour="grey50")+geom_point(alpha=.55,size=1.8)+
  geom_point(data=means,aes(y=estimate),size=3.2)+
  scale_x_continuous(breaks=0:5,labels=c("Intergenic","No vM10\nmatch","Outside RNA\nmodel",
                                         "Low","Middle","High"))+
  scale_colour_manual(values=palette)+coord_cartesian(ylim=c(-.48,.08))+
  labs(title="Distance matching reduced the difference between expression tiers",
       subtitle="Earlier comparison using one band above 50 kb. Larger points are means over dates.",
       y="H2AK119ub log₂ share change",x="Quiet bins by adult control nuclear RNA tertile")+
  style+theme(panel.grid.major.x=element_blank())
ggsave(file.path(fig,"expression_tiers.pdf"),rna,width=8.5,height=4.8,device=cairo_pdf)
cat(nrow(profiles),nrow(comparisons),nrow(tiers),"date records. Figures saved in",fig,"\n")
