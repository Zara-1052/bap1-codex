# 29_dna_counts/section_29dn08_opposing_responses.R
# How do comparisons over DNA pools differ from comparisons over genomic locations?
# Unit    one adult high-side minus low-side genotype effect per paired flank band
# Inputs  29dn07 equal-dyad estimates with ten shared CpGs per side
# Outputs plot inputs and figures/paired_modifications.pdf and PNG
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn08_opposing_responses.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
library(ggplot2)
effects <- fread(file.path(out,"quant_regions_effects.tsv.gz"))
figures <- "29_dna_counts/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
band_names <- c(inner="Tiles 1–2",near="Tiles 3–10",outer="Tiles 11–50")
measurements <- c(mc="5mCG",hmc="5hmCG",full="All modified CG")
colors <- c("DNA pools"="#1B7082","Chromosomes"="#9B4D38")

# 29dn08.1  Show how far each opposing component moves the total ----
# The two typed components share a usable-depth denominator.
# All modified CG also includes the unresolved calls. Each row
# needs at least ten shared CpGs on both sides of that summit.
main <- effects[mode=="equal" & group=="complete" & cohort=="adult" & min_cg==10]
methyl <- main[base=="mc",.(region,n,mc=estimate)]
hydroxy <- main[base=="hmc",.(region,n,hmc=estimate)]
combined <- main[base=="full",.(region,n,full=estimate)]
paired <- merge(merge(methyl,hydroxy,by=c("region","n")),combined,by=c("region","n"))
paired[,c("unresolved","opposed"):=list(full-mc-hmc,sign(mc)!=sign(hmc))]
print(paired)
write_precise(paired,file.path(out,"paired_components.tsv"))

# 29dn08.2  Compare the paired pool interval with whole-chromosome draws ----
# Both intervals have the same point estimate. Keep these two
# uncertainty sources separate. Tile offset is measured from the
# 1 kb tile containing the summit, which never enters the flanks.
focus <- main[base %in% names(measurements)]
display <- rbind(
  focus[,.(region,base,n,estimate,interval="DNA pools",lower=low,upper=high)],
  focus[,.(region,base,n,estimate,interval="Chromosomes",lower=chr_low,upper=chr_high)])
display[,mark:=measurements[base]]
display[,band:=sprintf("%s  (%s sites)",band_names[region],format(n,big.mark=",",trim=TRUE))]
write_precise(display,file.path(out,"plot_intervals.tsv"))
display[,mark:=factor(mark,levels=unname(measurements))]
display[,band:=factor(band,levels=rev(unique(display$band[order(match(display$region,names(band_names)))])))]
display[,interval:=factor(interval,levels=names(colors))]
dodge <- position_dodge(width=.44)
plot <- ggplot(display,aes(y=band,x=estimate,color=interval,shape=interval))+
  geom_vline(xintercept=0,linetype=2,color="grey35",linewidth=.4)+
  geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",position=dodge,width=.13,linewidth=.65)+
  geom_point(position=dodge,size=2.7)+
  scale_color_manual(values=colors,name=NULL)+
  scale_shape_manual(values=c("DNA pools"=16,"Chromosomes"=17),name=NULL)+
  facet_wrap(~mark,nrow=1)+
  labs(title="The opposing outer-flank shifts leave little change in total modification",
      subtitle="Adult DNA pools, grouped by the local H3K36me2 response. Each 1 kb tile offset is measured from the summit tile.",
      x="Mutant minus control on the higher-response side minus the same change on the lower side (percentage points)",
      y=NULL,caption="95% intervals use four matched pool differences or 3,000 whole-chromosome draws. Weights stay fixed within each band.")+
  theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
    legend.position="top",legend.justification="left",strip.text=element_text(face="bold"),
    plot.title=element_text(face="bold",size=14),plot.caption=element_text(hjust=0,color="grey30"))
ggsave(file.path(figures,"paired_modifications.pdf"),plot,width=12,height=4.9,device=cairo_pdf)
ggsave(file.path(figures,"paired_modifications.png"),plot,width=12,height=4.9,dpi=145,bg="white")
cat("Saved paired measurements in",out,"and the interval plot in",figures,"\n")
