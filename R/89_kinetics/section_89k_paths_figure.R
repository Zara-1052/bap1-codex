# 89_kinetics/section_89k_paths_figure.R
# How does a fitted explanation compare with a prediction in held-out pools?
# Unit is a path point in panel A or a pool-averaged 5hmCG value in B.
# Inputs are 89b endpoints, 89h held-out estimates and 89j path coordinates.
# Outputs in 89_kinetics are figures/paths.{pdf,png}, tables/path_labels.tsv,
# tables/observed_points.tsv and tables/prediction_points.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89k_paths_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "89_kinetics/tables"
figures <- "89_kinetics/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
paths <- read.delim(file.path(tables,"figure_paths.tsv"))
endpoints <- read.delim(file.path(tables,"endpoints.tsv"))
test <- read.delim(file.path(tables,"heldout.tsv"))
panels <- c("at_least_20","ac_down","ac_up")
palette <- c(linear="#747f8a",two_steps="#18608a",cycle="#803c72",observed="#b7462f")
ink <- "#1b293a"
soft <- "#526678"
theme_paths <- theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(),axis.line=element_line(colour=soft,linewidth=.35),
        plot.title=element_text(face="bold",size=12,colour=ink),
        plot.subtitle=element_text(size=10,colour=soft,margin=margin(b=9)),
        legend.position="bottom",legend.title=element_blank(),
        legend.text=element_text(size=10),plot.margin=margin(6,8,6,8))

# 1. Follow the P12 mutant composition as typed modification decreases
# from left to right. Mark the actual adult mutant with an open circle.
# All three curves stop at that same typed amount. Only the third curve
# has also used the adult H value to choose a rate.
labels <- paths %>% filter(fraction==1) %>%
  mutate(x_text=total-.95,y_text=h+case_when(path=="cycle" ~ .5,path=="two_steps" ~ -.27,TRUE ~ 0),
         label=sprintf("%.2f%%",h))
observed <- endpoints %>%
  filter(direction=="loss",selection=="at_least_20",stage %in% c("P12_mut","adult_mut")) %>%
  transmute(stage,total=mc+hmc,h=hmc)
write_precise(labels,file.path(tables,"path_labels.tsv"))
write_precise(observed,file.path(tables,"observed_points.tsv"))
print(labels)
left <- ggplot(paths,aes(total,h)) +
  geom_path(aes(colour=path,linetype=path),linewidth=.85) +
  geom_point(data=labels,aes(fill=path),size=3,shape=21,colour="white",show.legend=FALSE) +
  geom_text(data=labels,aes(x_text,y_text,label=label,colour=path),hjust=0,
            fontface="bold",size=3.2,show.legend=FALSE) +
  geom_point(data=filter(observed,stage=="P12_mut"),colour="white",
             fill=palette[["observed"]],shape=21,size=3.5) +
  geom_text(data=filter(observed,stage=="P12_mut"),aes(y=h-.95),label="P12",
            colour=palette[["observed"]],size=3.2,fontface="bold") +
  geom_point(data=filter(observed,stage=="adult_mut"),colour=palette[["observed"]],
             shape=1,size=4,stroke=1.1) +
  scale_colour_manual(values=palette,breaks=names(palette)[1:3],
                      labels=c("Linear","Two steps","Three steps, fitted")) +
  scale_fill_manual(values=palette) +
  scale_linetype_manual(values=c(linear="dashed",two_steps="solid",cycle="solid"),
                        breaks=names(palette)[1:3],labels=c("Linear","Two steps","Three steps, fitted")) +
  scale_x_reverse(limits=c(69,39),breaks=seq(65,40,-5),expand=c(0,0)) +
  scale_y_continuous(limits=c(10.7,25.5),breaks=seq(12,24,3),expand=c(0,0)) +
  labs(title="A   Three paths from the P12 mutant mean",
       subtitle="Each path stops at the observed adult typed total.",
       x="5mCG + 5hmCG (%)      →    Less modified CG",y="5hmCG (%)") +
  theme_paths + theme(panel.grid.major.x=element_blank())
if (interactive()) print(left)

# 2. A prediction uses only the control endpoints and P12 mutant level
# in each test set. Keep the same color for the same model in both panels.
# The H3K27ac subsets use continuous signal and a pooled fragment minimum.
counts <- endpoints %>% filter(direction=="loss",stage=="adult_mut",selection %in% panels) %>%
  select(selection,n_min,n_max)
points <- test %>%
  filter(direction=="loss",trained=="loss",metric=="h",selection %in% panels) %>%
  select(selection,complete,observed,two_steps=predicted,linear) %>%
  tidyr::pivot_longer(c(observed,two_steps,linear),names_to="estimate",values_to="h") %>%
  left_join(counts,by="selection",relationship="many-to-one") %>%
  mutate(line=3-match(selection,panels),y=line+case_when(estimate=="observed" ~ .2,
           estimate=="linear" ~ -.2,TRUE ~ 0),label=sprintf("%.1f",h))
stopifnot(nrow(points)==9,all(points$complete==8))
write_precise(points,file.path(tables,"prediction_points.tsv"))
print(points)
right <- ggplot(points,aes(y=y,colour=estimate)) +
  geom_segment(aes(x=14,xend=h,yend=y),linewidth=.55,alpha=.8) +
  geom_point(aes(x=h,fill=estimate),shape=21,colour="white",size=2.9,show.legend=FALSE) +
  geom_text(aes(x=h+.33,label=label),hjust=0,fontface="bold",size=3.2,show.legend=FALSE) +
  scale_colour_manual(values=palette,breaks=c("observed","two_steps","linear"),
                      labels=c("Observed","Two steps","Linear")) +
  scale_fill_manual(values=palette) +
  scale_x_continuous(limits=c(14,27),breaks=seq(15,27,3),expand=c(0,0)) +
  scale_y_continuous(limits=c(-.92,2.6),breaks=0:2,
                     labels=c("Higher H3K27ac","Lower H3K27ac","All"),expand=c(0,0)) +
  labs(title="B   Prediction in held-out pools",
       subtitle="The opposite sex and other chromosomes set the timing.",
       x="Adult mutant 5hmCG (%)",y=NULL) +
  theme_paths + theme(panel.grid.major.y=element_blank())

# 3. Show the window ranges, which vary across assignments. The subsets
# do not exhaust the main group because the middle signal class is omitted.
range_for <- function(name) {
  w <- filter(counts,selection==name)
  paste(format(c(w$n_min,w$n_max),big.mark=",",trim=TRUE),collapse="–")
}
footnote <- paste0(
  "The red circle marks observed adult 5hmCG. The three-step fit uses this value to choose its third rate. No intermediate ages were measured.\n",
  "Of ",range_for("at_least_20")," windows, ",range_for("ac_down")," have lower and ",
  range_for("ac_up")," have higher mutant H3K27ac. Rates illustrate possible trajectories.")
figure <- left + right + plot_layout(widths=c(1.06,1)) +
  plot_annotation(title="At the same typed total, the paths predict different 5hmCG levels",
    subtitle="Cerebellar windows losing at least 20 percentage points of modification in control development",
    caption=footnote,theme=theme(plot.title=element_text(face="bold",colour=ink,size=16),
      plot.subtitle=element_text(size=11,colour=soft,margin=margin(b=10)),
      plot.caption=element_text(size=10,colour=soft,hjust=0,lineheight=1.25),
      plot.margin=margin(12,14,12,14)))
ggsave(file.path(figures,"paths.pdf"),figure,width=12,height=6,device=cairo_pdf)
ggsave(file.path(figures,"paths.png"),figure,width=12,height=6,dpi=190,bg="white")
cat("Figure saved under",figures,"\n")
