# 43_specificity/section_43f_specificity_figure.R
# How do the independent rankings and matched estimates compare?
# Unit: a decile of sites or an adjusted group difference in percentage points.
# Inputs: 43c split effects and support, 43e overlap-weighted effects.
# Outputs: 43_specificity/figures/specificity.pdf, tables/figure_*.tsv.
# Working directory: research/R
# Rscript 43_specificity/section_43f_specificity_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("shared/precision.R")
tables <- "43_specificity/tables"
figures <- "43_specificity/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read_results <- function(tag) data.table::fread(file.path(tables,paste0(tag,".tsv")),
                                                na.strings = "NA",data.table = FALSE)
split_effects <- read_results("split_effects")
support <- read_results("split_support")
adjusted <- read_results("overlap_effects")
ages <- c(P12="#126965",adult="#ac4626")
zones <- c(core_h="#27698d",flank_h="#b95e10")
models <- c("sequence_ATAC","preexisting","also_match_ub","also_match_ac","also_match_response")
labels <- c("Sequence and ATAC","Baseline panel","Panel + ΔUb","Panel + Δac","Panel + all three Δ")
theme_lab <- theme_minimal(base_size=11) + theme(legend.position="bottom",legend.title=element_blank(),
   panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=11.5),
   plot.margin=margin(8,10,6,8),legend.text=element_text(size=9))

# 1. The two rankings share the same DNA pools. The independent part is
# the comparison with held-out accessibility measured in the other collection.
across_deciles <- filter(split_effects,reference=="lineage",width==401,min_signal==10) %>%
  mutate(collection=if_else(train==min(train),"March","July"),
         x=decile + if_else(collection=="March",-.045,.045))
spatial <- filter(across_deciles,outcome=="spatial_h")
counts <- support %>% filter(reference=="lineage",width==401,min_signal==10) %>% arrange(train)
stopifnot(all(table(spatial$train)==10), all(as.numeric(tapply(spatial$n,spatial$train,sum))==counts$n))
decile_axis <- list(geom_hline(yintercept=0,linetype=2,colour="grey55"),
  scale_x_continuous(breaks=1:10,labels=c("Lower",as.character(2:9),"Higher")),
  xlab("ATAC change decile in ranking set"),theme_lab)
a <- ggplot(spatial,aes(x,holdout,colour=collection,shape=collection)) + decile_axis +
  geom_line(linewidth=.8) + geom_point(size=2.1) +
  scale_colour_manual(values=c(March="#166c71",July="#aa4432"),breaks=c("March","July"),
                      labels=paste0(c("March","July")," (",format(counts$n,big.mark=",")," sites)")) +
  scale_shape_manual(values=c(March=16,July=15),breaks=c("March","July"),
                     labels=paste0(c("March","July")," (",format(counts$n,big.mark=",")," sites)")) +
  labs(title="A   The other ATAC collection retains the gradient",y="Held-out ATAC change (log₂)")

# 2. Separate the two arms of the spatial contrast before subtracting.
# Ribbons reflect variation across the four adult pool differences.
position <- filter(across_deciles,outcome %in% names(zones))
line_types <- scale_linetype_manual(values=c(March="solid",July="dashed"),guide="none")
b <- ggplot(position,aes(x,delta,colour=outcome,linetype=collection,
                         group=interaction(outcome,collection))) + decile_axis +
  geom_ribbon(aes(ymin=lo,ymax=hi,fill=outcome),alpha=.13,colour=NA,show.legend=FALSE) +
  geom_line(linewidth=.8) + geom_point(size=1.6) + line_types +
  scale_fill_manual(values=zones) + scale_colour_manual(values=zones,labels=c("Center","Flanks")) +
  labs(title="B   Center and flank effects have opposite signs",y="Mutant − control 5hmCG (pp)")
ages_table <- spatial %>% select(train,collection,decile,n,x,P12=early,adult=delta) %>%
  tidyr::pivot_longer(c(P12,adult),names_to="age",values_to="change")
c_plot <- ggplot(ages_table,aes(x,change,colour=age,linetype=collection,
                  group=interaction(age,collection))) + decile_axis +
  geom_line(linewidth=.8) + geom_point(size=1.6) + line_types +
  scale_colour_manual(values=ages,breaks=c("P12","adult"),labels=c("P12","Adult")) +
  labs(title="C   The spatial contrast grows in adults",y="Center − flank 5hmCG change (pp)")

# 3. The last panel uses the lab's tested peaks. Matching the three
# concurrent changes adjusts for H2AK119ub, H3K27ac and H3K27me3.
matched <- adjusted %>% filter(reference=="small",train_batch==0,outcome=="spatial_h") %>%
  mutate(row=match(model,models) + if_else(case=="loss",-.13,.13))
stopifnot(nrow(matched)==10,!anyNA(matched$row))
d <- ggplot(matched,aes(difference,row,colour=case)) +
  geom_vline(xintercept=0,colour="grey55",linetype=2) +
  geom_segment(aes(x=lo,xend=hi,yend=row),linewidth=.7) + geom_point(size=2.6) +
  scale_y_reverse(breaks=1:5,labels=labels,limits=c(5.5,.5)) +
  scale_colour_manual(values=c(loss="#ac4626",gain="#126965"),breaks=c("loss","gain"),
                      labels=c("Lower ATAC","Higher ATAC")) +
  labs(title="D   The contrast after matching",x="Excess spatial 5hmCG change (pp)",y=NULL) + theme_lab
for (tag in c("spatial","position","ages_table","matched"))
  write_precise(get(tag),file.path(tables,paste0("figure_",tag,".tsv")))
combined <- (a|b)/(c_plot|d) + plot_annotation(
  title="Spatial 5hmCG changes track accessibility in both adult ATAC collections",
  subtitle=paste("At atlas sites, rank on three controls and three mutants. Test on the other six.",
                 "Solid lines rank in March, dashed lines in July (B and C)."),
  caption=paste("D uses a separate panel of lab ATAC peaks with 24,194 small-change reference sites. Ub = H2AK119ub, ac = H3K27ac. Third mark = H3K27me3.",
                "The same DNA pools enter both rankings. Shading and bars show 95% intervals over biological pools. pp = percentage points.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",size=15.5),plot.caption=element_text(hjust=0,colour="#354655"),
              plot.margin=margin(15,15,12,15)))
ggsave(file.path(figures,"specificity.pdf"),combined,width=11.7,height=8.6,device=cairo_pdf)
cat("Saved summaries and four panels in",tables,"and",figures,"\n")
