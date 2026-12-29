# 62_mixture_critique/section_62x_control_balance.R
# How far do held-out control levels still differ after matching screening controls?
# Unit    KR minus Ac control percentage points across each adult omission.
# Inputs  62t2 and 62t4 rescreen means, 62w chemical slope and interval estimates.
# Outputs 62_mixture_critique/tables/{pool_balance_range,pool_plot,chemical_plot}.tsv
#         and 62_mixture_critique/figures/pool_omissions.pdf.
# From research/R in cleave run   Rscript 62_mixture_critique/section_62x_control_balance.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("62_mixture_critique/dna_inputs.R")
figures <- Sys.getenv("DNA_REVIEW_FIGURES","62_mixture_critique/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
effects <- read.delim(file.path(out,"rescreen.tsv"))
sensitivity <- read.delim(file.path(out,"rescreen_count_means.tsv"))
chemistry <- read.delim(file.path(out,"sampling.tsv"))

# 1. The historical upper endpoint equals the rounded no-deletion value,
# −1.23. Include all seven fits. Omitting F2 gives a smaller absolute
# imbalance, so the endpoint is −1.22. No measurement changes.
endpoints <- function(x,method) {
  i <- c(which.min(x$diff_C_H),which.max(x$diff_C_H))
  data.frame(method,endpoint=c("lower","upper"),omitted=x$exclude[i],
    KR_minus_Ac=x$diff_C_H[i],corrected=sprintf("%.2f",x$diff_C_H[i]))
}
ranges <- bind_rows(endpoints(effects,"stored tile decisions"),
                    endpoints(sensitivity,"count decisions"))
ranges$written <- c("-1.92","-1.23",NA,NA)
print(ranges)
write_precise(ranges,file.path(out,"pool_balance_range.tsv"))

# 2. Show the two arm changes separately. Each row averages both P12
# screens and all retained adult pairs. No interval treats the seven
# rows as independent. The second panel uses paired genomic omissions.
order <- c("none","F1","F2","M1","M2","B1","B2")
panel <- effects[match(order,effects$exclude),]
points <- bind_rows(data.frame(omit=panel$exclude,arm="KR",points=panel$KR_T),
                    data.frame(omit=panel$exclude,arm="Ac",points=panel$Ac_T))
terms <- c("target","uniform","target_only","uniform_only","disjoint_difference")
labels <- c("15% target","0.5% uniform","Target only","Uniform only","Uniform only minus target only")
slopes <- chemistry %>% filter(term=="M_minus_H",sample %in% terms) %>%
  mutate(label=labels[match(sample,terms)])
write_precise(points,file.path(out,"pool_plot.tsv"))
write_precise(slopes,file.path(out,"chemical_plot.tsv"))

base <- theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
        plot.title=element_text(face="bold",size=12),legend.position="bottom")
a <- ggplot(points,aes(points,factor(omit,levels=rev(order)),colour=arm)) +
  geom_vline(xintercept=0,colour="grey65") + geom_point(size=2.7) +
  scale_colour_manual(values=c(KR="#1F5C84",Ac="#AD4A2D"),breaks=c("KR","Ac")) +
  scale_x_continuous(limits=c(-11,7),breaks=c(-10,-5,0,5)) +
  labs(title="A   Removing adult pools",x="Mutant minus control modified CG (points)",
       y="Pair or batch removed",colour=NULL) + base
b <- ggplot(slopes,aes(value,factor(label,levels=rev(labels)))) +
  geom_vline(xintercept=0,colour="grey65") +
  geom_segment(aes(x=lo,xend=hi,yend=factor(label,levels=rev(labels))),colour="#21665B",linewidth=.8) +
  geom_point(size=2.7,colour="#21665B") +
  scale_x_continuous(breaks=seq(-1,1.5,.5)) +
  labs(title="B   Comparing chemical contributions",x="5mCG minus 5hmCG slope change (points per SD)",y=NULL) + base
plot <- a+b+plot_layout(widths=c(1,1.1))+
  plot_annotation(title="Adult changes in selected normal gains",
    caption=paste("KR and Ac are matched on four binned control measurements. B1 and B2 omit a whole adult batch.",
      "The 95% intervals omit one autosome at a time. Both DNA assays used the same mice.",sep="\n"))
path <- file.path(figures,"pool_omissions.pdf")
ggsave(path,plot,width=11.6,height=4.7,device=cairo_pdf)
cat("Saved plot and input tables in",path,"and",out,"\n")
