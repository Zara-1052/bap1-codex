# 80_discordance/section_80n_prediction_figure.R
# Which additional signals help predict total CG, H share or protected CAC?
# Unit: held-out improvement in Q² for the same 86,553 eligible bins.
# Inputs: 80h linear and 80j tree comparisons.
# Outputs: 80_discordance/tables/prediction_plot.tsv and figures/prediction.pdf
# Working directory: research/R
# Rscript 80_discordance/section_80n_prediction_figure.R
# New display of the reported model comparisons.

suppressPackageStartupMessages({library(dplyr);library(ggplot2)})
source("shared/precision.R")
tables <- "80_discordance/tables"
out <- "80_discordance/figures"
dir.create(out,showWarnings=FALSE)
linear <- read.delim(file.path(tables,"linear_results.tsv"))
trees <- read.delim(file.path(tables,"tree_results.tsv"))
labels <- c(adult_T="Total modified CG",adult_share="5hmCG share",all_CAC_diff="Protected CAC")
families <- c(added_histone_U="H2AK119ub",added_acetylation="H3K27ac",added_RNA="Nuclear RNA",
             added_architecture="Compartment PC1")
colours <- c("Ridge, counts"="#0E5876","Ridge, ranks"="#B54927","Trees, counts"="#278470")

# 1. Keep the adjustments and the chromosomes of the full analysis.
# A one-point gain on this scale equals 0.01 additional Q².
plot_data <- bind_rows(linear,trees) %>% filter(cohort=="all",outcome %in% names(labels),
                comparison %in% names(families)) %>%
  mutate(fit=case_when(method=="tree"~"Trees, counts",mode=="rank"~"Ridge, ranks",TRUE~"Ridge, counts"),
         gain=100*delta,lower=100*genome_lo,upper=100*genome_hi,
         line=5-match(comparison,names(families))+.22*(2-match(fit,names(colours))))
stopifnot(nrow(plot_data)==36L,n_distinct(plot_data$n)==1L)
print(filter(plot_data,fit=="Ridge, counts") %>% select(comparison,outcome,n,gain,lower,upper))
write_precise(plot_data,file.path(tables,"prediction_plot.tsv"))

# 2. Read back the means and the deletion ranges. A mark can be
# represented by ranks even in a count model when no raw count
# version existed. Column names in 80g identify the two designs.
x <- read.delim(file.path(tables,"prediction_plot.tsv"))
x$target <- factor(x$outcome,names(labels),labels)
x$fit <- factor(x$fit,names(colours))
ink <- "#142F40"
plot <- ggplot(x,aes(gain,line,colour=fit,shape=fit))+
  geom_hline(yintercept=c(1.5,2.5,3.5),colour="#DBE6EA",linewidth=.4)+
  geom_vline(xintercept=0,colour="#92A6B0",linewidth=.45)+
  geom_segment(aes(x=lower,xend=upper,yend=line),linewidth=.8,show.legend=FALSE)+
  geom_point(size=2.85)+facet_wrap(~target,nrow=1)+
  scale_colour_manual(values=colours)+scale_shape_manual(values=c(16,17,15))+
  scale_x_continuous(breaks=seq(0,12,3),limits=c(-.45,12),expand=expansion(0))+
  scale_y_continuous(breaks=1:4,labels=rev(families),limits=c(.55,4.45),expand=expansion(0))+
  labs(title="Which measurements improve prediction on held-out chromosomes?",
       subtitle="Each row adds the indicated changes to a model that already includes the other signals and their levels.",
       y=NULL,x="Gain in variance explained (100 × change in Q²)",
       caption=paste("Segments show chromosome omission intervals at fixed predictions. All estimates use the same 86,553 adult 25 kb bins.",
         "Ridge holds out one chromosome and trees hold out chromosome groups. Count models use rank signals where counts are unavailable.",
         "H2AK119ub, H3K27ac and PC1 terms include both ages. A predictive gain does not establish a causal pathway.",sep="\n"))+
  theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
      panel.grid.major.x=element_line(colour="#EBF0F3",linewidth=.35),panel.spacing=unit(1.3,"lines"),
      legend.position="top",legend.title=element_blank(),legend.justification="left",
      legend.margin=margin(4,0,5,0),axis.text.y=element_text(face="bold",colour=ink),
      axis.title.x=element_text(margin=margin(t=10),size=11,colour=ink),
      strip.text=element_text(size=11.5,face="bold",colour=ink,margin=margin(b=8)),
      plot.title=element_text(colour=ink,size=16,face="bold"),plot.subtitle=element_text(colour="#455F6F"),
      plot.caption=element_text(hjust=0,lineheight=1.25,size=9.2,colour="#455F6F",margin=margin(t=14)),
      plot.title.position="plot",plot.caption.position="plot",plot.margin=margin(14,18,14,18))
ggsave(file.path(out,"prediction.pdf"),plot,width=11.3,height=6.25,device=cairo_pdf)
cat("Saved",file.path(out,"prediction.pdf"),"\n")
