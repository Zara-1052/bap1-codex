# 97_explanations/section_97ex21_center_figure.R
# Why do the discussion notes give different estimates at the center?
# Unit    Weighted mean total modified CG in a set of 500 bp windows.
# Inputs  97ex04 whole-window means and 97ex05 band-specific means.
# Outputs 97_explanations/figures/centers.{tsv,pdf}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex21_center_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("shared/precision.R")
input <- "97_explanations/tables"
out <- "97_explanations/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
windows <- read.delim(file.path(input,"window_means.tsv"))
spatial <- read.delim(file.path(input,"spatial_means.tsv"))
names_by_group <- c(KR="H3K4me3 and RING1B gain",Ac="H3K27ac loss")
labels <- c(calibrated="Control DNA match",additional="Also match other responses",
   read_only="Separate match on H2AK119ub",spatial="Require local DNA profiles",
   common="Require external DNA profiles")
ink <- c(KR="#604390",Ac="#156A58")

# 1. Separate whole-window selection and the two subsequent changes
# in shared support. The change in each row compares the same sites
# in mutant and control. Each pair of rows reuses the adult tissue.
initial <- windows %>% transmute(arm,population,control=adult_control,mutant=adult_mutant,
           comparison=adult,minimum=low_n,maximum=high_n)
restricted <- spatial %>% filter(band=="core",population %in% c("spatial","common")) %>%
     transmute(arm,population,control=adult_C,mutant=adult_M,comparison=adult,minimum,maximum)
points <- bind_rows(initial,restricted) %>%
  mutate(label=labels[population],row=length(labels)+1L-match(population,names(labels)),
         arm=factor(arm,levels=names(names_by_group)),
         point_label=sub("^-","−",sprintf("%+.2f",comparison))) %>% arrange(arm,desc(row))
stopifnot(!anyNA(points),all(table(points$arm,points$population)==1L),
          max(abs(points$mutant-points$control-points$comparison))<1e-10)
print(points[c("label","arm","control","mutant","point_label")])
write_precise(points,file.path(out,"centers.tsv"))

# 2. The same horizontal scale shows both groups. The signed label
# gives mutant minus control before rounding. A response-adjusted match
# changes the question and can remove variation related to the effect.
chart <- ggplot(points,aes(y=row,colour=arm)) +
  geom_hline(yintercept=3.5,linewidth=.35,colour="grey75") +
  geom_segment(aes(x=control,xend=mutant,yend=row),linewidth=.85) +
  geom_point(aes(x=control),size=3,shape=21,stroke=1,fill="white") +
  geom_point(aes(x=mutant),size=2.8) +
  geom_text(aes(x=76.8,label=point_label),size=3.7,hjust=1,fontface="bold") +
  facet_grid(~arm,labeller=labeller(arm=as_labeller(names_by_group))) +
  scale_colour_manual(values=ink,guide="none") +
  scale_x_continuous(limits=c(53,77),breaks=seq(55,70,5),expand=expansion(mult=.01)) +
  scale_y_continuous(breaks=seq_along(labels),labels=rev(unname(labels)),limits=c(.5,5.5),expand=c(0,0)) +
  labs(title="How the window definition changes the adult comparison",
       subtitle="Open circles show controls. Filled circles show mutants. Labels give the change in percentage points.",
       x="Adult total modified CG at the center (%)",y=NULL,
       caption=paste("The first two rows use different adjustment sets.",
                     "The last three start from the same H2AK119ub match.",
                     "All estimates reuse four adult DNA pool pairs.")) +
  theme_minimal(base_size=12) +
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        axis.text.y=element_text(colour="grey20"),strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold",size=15),plot.title.position="plot",
        plot.caption.position="plot",plot.caption=element_text(hjust=0,size=9.2),
        panel.spacing=grid::unit(18,"pt"),plot.margin=margin(14,16,14,14))
ggsave(file.path(out,"centers.pdf"),chart,width=11.6,height=5,device=cairo_pdf)
cat("Saved the adult comparison and its plot data in",out,"\n")
