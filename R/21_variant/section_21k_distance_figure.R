# 21_variant/section_21k_distance_figure.R
# Does the distance with the clearest H2AK119ub response predict DNA changes?
# Unit: split and batch summaries of anchored pairs or fixed adjacent pairs.
# Inputs: 21d split correlations, 21e weighted responses, 21i predictive Q².
# Outputs: tables/plot_*.tsv and figures/scale.pdf and .png.
# Working directory: research/R
# Rscript 21_variant/section_21k_distance_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
out <- "21_variant/tables"
fig <- "21_variant/figures"
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
measure <- fread(file.path(out,"panel.tsv"))
response <- fread(file.path(out,"balanced.tsv"))
prediction <- fread(file.path(out,"grid_prediction.tsv.gz"))
mark_names <- c(ub="H2AK119ub",ac="H3K27ac",z="H2A.Z",atac="ATAC")
mark_colours <- c(ub="#993d39",ac="#146b94",z="#99620d",atac="#276d51")
dna_colours <- c(mc="#963e37",hmc="#146f92",sum="#4d4954")
dna_names <- c(mc="5mCG",hmc="5hmCG",sum="Classified sum")
bands <- c("0–0.4","0.2–0.8","0.5–2","2–5","5–12.5","12.5–50")

# 21k.1  Keep sensitivity ranges distinct from confidence limits ----
# The two displayed grids have different origins. Left and right arms are
# defined around a chosen center only in the two top panels.
agreement <- measure[reference=="lineage" & assay %in% names(mark_names),
                     .(band,mark=assay,split_r,n)]
adjusted <- response[selector=="ub" & model=="baseline_DNA"]
stopifnot(all(adjusted$supported),all(adjusted[,.N,by=.(band,outcome)]$N==4L))
arms <- adjusted[, .(observed=mean(effect),low=min(effect),high=max(effect)),by=.(band,outcome)]
model_values <- prediction[model=="adjusted" & mark %in% names(mark_names) & target %in% names(dna_names)]
stopifnot(all(model_values[,.N,by=.(arm_kb,mark,target)]$N==4L))
grid <- model_values[, .(observed=100*mean(last),low=100*min(last),high=100*max(last)),by=.(arm_kb,mark,target)]
print(arms[order(band,outcome)])
fwrite(agreement,file.path(out,"plot_agreement.tsv"),sep="\t")
fwrite(arms,file.path(out,"plot_arms.tsv"),sep="\t")
fwrite(grid,file.path(out,"plot_grid.tsv"),sep="\t")

# 21k.2  First separate measurement agreement from the biological response ----
mark_scale <- scale_colour_manual(values=mark_colours,breaks=names(mark_names),labels=mark_names,name=NULL)
shape_scale <- scale_shape_manual(values=c(ub=16,ac=15,z=18,atac=17),
                                  breaks=names(mark_names),labels=mark_names,name=NULL)
band_scale <- scale_x_continuous(breaks=0:5,labels=bands)
theme_plot <- theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        plot.title=element_text(size=12,face="bold"),legend.position="bottom",
        axis.text.x=element_text(size=9))
p_agree <- ggplot(agreement,aes(band,split_r,colour=mark,shape=mark)) +
  geom_hline(yintercept=0,colour="grey60",linetype=3) +
  geom_line(linewidth=.75) + geom_point(size=2.3) + mark_scale + shape_scale + band_scale +
  labs(title="Agreement between chromatin groups", x="Distance from the atlas center (kb)",
       y="Pearson correlation") + theme_plot
arms[, outcome := factor(outcome,levels=names(dna_names))]
p_arms <- ggplot(arms,aes(band,observed,ymin=low,ymax=high,group=outcome,colour=outcome)) +
  geom_hline(yintercept=0,colour="grey60",linetype=3) +
  geom_pointrange(position=position_dodge(width=.55),linewidth=.55) +
  scale_colour_manual(values=dna_colours,labels=dna_names,name=NULL) + band_scale +
  labs(title="Higher versus lower H2AK119ub response",x="Distance from the atlas center (kb)",
       y="Difference in mutant effect\n(percentage points)") + theme_plot

# 21k.3  The lower panels quantify each assay's contribution to prediction ----
# A fitted association need not improve prediction on a withheld chromosome.
# Include even negative increments in the shared vertical range.
grid[, target := factor(target,levels=names(dna_names),labels=dna_names)]
p_grid <- ggplot(grid,aes(arm_kb,observed,colour=mark,shape=mark)) +
  geom_hline(yintercept=0,colour="grey60",linetype=3) +
  geom_ribbon(aes(ymin=low,ymax=high,fill=mark),colour=NA,alpha=.13,show.legend=FALSE) +
  geom_line(linewidth=.75) + geom_point(size=2.1) +
  facet_wrap(~target,nrow=1L) +
  scale_x_log10(breaks=c(1,4,8,25,100,400),labels=c("1","4","8","25","100","400")) +
  scale_fill_manual(values=mark_colours,guide="none") + mark_scale + shape_scale +
  labs(title="Contribution of each mark added last to the adjusted model",
       x="Width of each adjacent window (kb)",y="Increment in held-out Q² × 100") +
  theme_plot + theme(strip.text=element_text(face="bold"))
p <- ((p_agree + p_arms) / p_grid) +
  plot_layout(heights=c(1,1.08)) +
  plot_annotation(title="The position of a chromatin change and its predictive value depend on scale",
                  subtitle="Paired arms around normal atlas sites above and a fixed genome grid below",
                  caption=paste("The upper right panel balances initial differences in the strongest fifth of H2AK119ub asymmetries.",
                                "Ranges span four combinations of library split and DNA batch. They describe sensitivity. Each batch has two pools per genotype.",
                                sep="\n"),
                  theme=theme(plot.title=element_text(size=16,face="bold"),
                              plot.caption=element_text(hjust=0,size=10)))
ggsave(file.path(fig,"scale.pdf"),p,width=12.8,height=8.7,device=cairo_pdf)
ggsave(file.path(fig,"scale.png"),p,width=12.8,height=8.7,dpi=165)
cat("Saved plot tables in",out,"and scale.pdf and .png in",fig,"\n")
