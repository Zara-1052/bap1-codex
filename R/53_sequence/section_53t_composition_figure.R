# 53_sequence/section_53t_composition_figure.R
# Can a CpG with a higher oxidation score have a lower 5hmCG percentage?
# Unit: within-window slope in percentage points per reference SD.
# Inputs: 53j individual adult pool coefficients, 53s lab and He components.
# Outputs: 53_sequence/tables/{figure_composition.tsv,figure_control_pools.tsv,
# plot_composition.rds} and figures/composition.pdf
# Working directory: research/R
# Rscript 53_sequence/section_53t_composition_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "53_sequence/tables"
figures <- "53_sequence/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
components <- c("T","H","amount","remainder","sample1_H","sample2_H")
groups <- c("stable","gain","loss")
group_colour <- c(stable="#54677B",gain="#13766E",loss="#803B8C")
term_colour <- c(H="#18798F",amount="#76579B",remainder="#B25918")
read_table <- function(name) data.table::fread(file.path(tables,name),data.table=FALSE,na.strings="NA")

# 1. Use the measured 5mC-substrate score TM. Check the decomposition
# for every plotted group, including each bin of adult control levels.
d <- bind_rows(read_table("decomposed_lab.tsv.gz"),read_table("decomposed_He.tsv.gz")) %>%
  filter(series %in% c("lab","He"),feature=="TM",component %in% components,
         grepl("^(loss|stable|gain)(_C[0-9]+|_ac_loss)?$",group))
wide <- d %>% select(series,group,effect,component,value) %>% tidyr::pivot_wider(names_from=component,values_from=value)
stopifnot(max(abs(wide$H-wide$amount-wide$remainder))<1e-8,
          max(abs(wide$H-(wide$sample1_H+wide$sample2_H)/2))<1e-8)
plot_table <- d %>% filter(effect %in% c("P12_ctrl","adult_ctrl","adult_mut","adult","He7","He79")) %>%
  mutate(direction=sub("_.*","",group),band=as.integer(sub("^.*_C","",ifelse(grepl("_C",group),group,NA))),
         midpoint=band+5,k27ac_lower=endsWith(group,"_ac_loss"))
pools <- read_table("lab_effects.tsv.gz") %>% filter(group %in% groups,feature=="TM",model=="common",
                effect=="adult_ctrl",outcome=="H",version=="primary")
ids <- c("F1","F2","M1","M2")
stopifnot(nrow(pools)==3,max(abs(rowMeans(pools[ids])-pools$value))<1e-8)
write_precise(plot_table,file.path(tables,"figure_composition.tsv"))
write_precise(pools,file.path(tables,"figure_control_pools.tsv"))

# 2. First separate the measured slope into two additive contributions.
# Each term has its own interval across chromosome deletions. The
# remainder can oppose the amount term even when their sum is negative.
bars <- plot_table %>% filter(group %in% groups,effect=="adult_ctrl",component %in% names(term_colour)) %>%
   mutate(group=factor(group,groups),component=factor(component,names(term_colour)),
          y=(3-as.integer(group))*1.08+.255*(2-as.integer(component)),
          label=value+if_else(value>=0,.23,-.23))
print(bars[c("group","component","value","lo","hi")])

# 3. In the lab use the four actual pools. The older public series
# has two mice per age. Show distinct donors rather than screen repeats.
centers <- plot_table %>% filter(group %in% groups,effect %in% c("adult_ctrl","He7","He79"),component=="H") %>%
    mutate(group=factor(group,groups),age=match(effect,c("adult_ctrl","He7","He79")),
           x=age+(as.integer(group)-2)*.225)
observations <- lapply(seq_len(nrow(centers)),function(i) {
  row <- centers[i, ]
  key <- as.character(row$group)
  if (row$age==1L) {
    y <- as.numeric(pools[pools$group==key,ids])
    labels <- ids
  } else {
    selected <- filter(plot_table,group==key,effect==row$effect)
    y <- selected$value[match(c("sample1_H","sample2_H"),selected$component)]
    labels <- c("mouse 1","mouse 2")
  }
  stopifnot(abs(mean(y)-row$value)<1e-7)
  data.frame(group=row$group,age=row$age,observation=labels,measured=y,x=row$x+seq(-.064,.064,length.out=length(y)))
}) %>% bind_rows()
curves <- filter(plot_table,component=="H",effect %in% c("adult_ctrl","adult"),!is.na(midpoint)) %>%
  mutate(direction=factor(direction,groups)) %>% arrange(effect,direction,midpoint)
stopifnot(min(curves$tiles_min)>=200L)
saveRDS(list(bars=bars,centers=centers,points=observations,curves=curves),file.path(tables,"plot_composition.rds"))

# 4. Pair the contribution plot and control check with fine bins of
# measured chemistry. The two lower panels have different vertical units.
ink <- "#203548"
style <- theme_minimal(base_size=10.5)+
  theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
     axis.title=element_text(colour=ink),plot.title=element_text(size=12,colour=ink,face="bold"),
     plot.margin=margin(8,12,9,9),legend.title=element_blank(),legend.position="top",
     legend.key.height=grid::unit(.28,"cm"))
colours <- scale_colour_manual(values=group_colour,breaks=groups,labels=c("Stable","Gain","Loss"))
A <- ggplot(bars,aes(y=y,colour=component))+
   geom_vline(xintercept=0,colour="grey65")+
   geom_segment(aes(x=0,xend=value,yend=y),linewidth=2.5)+
   geom_segment(aes(x=lo,xend=hi,yend=y),colour=ink,linewidth=.64)+
   geom_text(aes(x=label,hjust=if_else(value<0,1,0),label=sprintf("%+.2f",value)),
             size=3.1,fontface="bold",show.legend=FALSE)+
   scale_colour_manual(values=term_colour,breaks=names(term_colour),
                  labels=c("Observed","From total","Remainder"))+
   scale_y_continuous(breaks=c(2.16,1.08,0),labels=c("Stable","Gain","Loss"),limits=c(-.55,2.72))+
   scale_x_continuous(limits=c(-5.2,2.95))+
   labs(title="A   Contributions to the adult control slope",x="5hmCG (points per score SD)",y=NULL)+style+
   theme(panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour="grey90"))
B <- ggplot(centers,aes(x,value,colour=group))+
   geom_hline(yintercept=0,colour="grey60")+
   geom_segment(aes(x=x-.086,xend=x+.086,yend=value),linewidth=.95)+
   geom_point(data=observations,aes(y=measured),size=2,shape=21,fill="white",stroke=.8)+colours+
   scale_x_continuous(breaks=1:3,labels=c("Adult control\nevoC","7 weeks\nTAB-seq","79 weeks\nTAB-seq"))+
   coord_cartesian(ylim=c(-4.35,2.5),xlim=c(.51,3.49))+
   labs(title="B   Independent TAB-seq comparisons",x=NULL,y="5hmCG (points per score SD)")+style
by_group <- function(comparison,title,y_label,bounds) {
  q <- filter(curves,effect==comparison)
  limits <- range(c(bounds,q$lo,q$hi))
  ggplot(q,aes(midpoint,value,colour=direction))+
    geom_hline(yintercept=0,colour="grey60")+geom_line(linewidth=.75)+
    geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.57)+geom_point(size=2)+colours+
    scale_x_continuous(breaks=seq(0,100,20),limits=c(0,100))+
    coord_cartesian(ylim=limits)+
    labs(title=title,x="Modified CG in separate adult controls (%)",y=y_label)+style
}
C <- by_group("adult_ctrl","C   Comparing similar regional levels","Control 5hmCG (points per score SD)",c(-5.85,3.4))
D <- by_group("adult","D   How Bap1 loss changes the slope","Mutant − control (points per score SD)",c(-1.25,2.63))
figure <- (A | B) / (C | D) + plot_annotation(
  title="CpGs favored in vitro can carry less 5hmCG in adult cerebellum",
  subtitle="Nearby CpGs in 500 bp windows   /   Higher scores indicate more favorable oxidation of 5mC in vitro",
  caption=paste("Gain and loss require at least 20 points of normal change. Stable windows change by at most 5 points.",
      "B shows four lab pools and two mice at each external age. C and D join 10-point control bins. Intervals omit one autosome at a time.",
      "The score represents a laboratory preference measured on a substrate. It cannot establish TET activity in the tissue.",sep="\n"),
  theme=theme(plot.title=element_text(face="bold",colour=ink,size=17),plot.subtitle=element_text(colour=ink),
              plot.caption=element_text(size=9,hjust=0,lineheight=1.28),plot.margin=margin(15,17,15,17)))
path <- file.path(figures,"composition.pdf")
ggsave(path,figure,width=12.7,height=9.1,device=cairo_pdf)
cat("Saved",path,"\n")
