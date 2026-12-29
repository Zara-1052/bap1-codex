# 69_granule_dna/section_69gd17_development_figure.R
# How large is the change in strand preference, and which forms contribute?
# Unit    One four-screen estimate, conditional on the measured libraries.
# Inputs  69gd10–11 full series and technical variants, 69gd16 shared-age results.
# Outputs 69_granule_dna/figures/development.{pdf,png,svg} and four input tables.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd17_development_figure.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})
source("shared/precision.R")
tables <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
out <- "69_granule_dna/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
filters <- c("main","r1","r2","lane1","lane2","earliest","latest","short","long","high_quality","last_copy")
captions <- c("Primary","Read 1","Read 2","Lane 1","Lane 2","Earlier cycles","Later cycles",
              "<250 bp","250–600 bp","Quality ≥30","Last duplicate")
navy <- "#192B40"
muted <- "#536C85"
blue <- "#126498"
red <- "#B64A2A"
green <- "#00766D"
purple <- "#6B389E"

# 1. For every plotted comparison, retain the matched age values, the
# direct age change and the number of sites across the four screens.
# A gain-minus-loss difference has two denominators, no single site count.
get_mode <- function(key) {
  path <- file.path(tables,"all",key)
  findings <- read.delim(paste0(path,".tsv.gz"))
  eligible <- read.delim(paste0(path,"_coverage.tsv.gz"))
  rows <- findings %>%
    filter(group %in% c("gain","loss","gain_minus_loss"),
           (method=="aligned" & endpoint=="gap" & coverage=="paired1" & assay=="T") |
           (method=="score" & endpoint=="A" & coverage=="paired1" & assay=="T") |
           (method=="score" & endpoint=="A" & coverage=="same1")) %>%
    mutate(order=if_else(coverage=="paired1",if_else(method=="aligned",1L,2L),3L)) %>%
    arrange(match(group,c("gain","loss","gain_minus_loss")),order,match(assay,c("T","M","H")),
            match(stage,c("P7","P21","change")))
  by <- c("mode","group","method","coverage","assay")
  support <- eligible %>% group_by(across(all_of(by))) %>%
    summarise(n_min=min(n),n_max=max(n),valid=n()==4L & all(lowest>=minimum),.groups="drop")
  joined <- left_join(rows,support,by=by,relationship="many-to-one")
  stopifnot(nrow(joined)==45L,all(joined$valid[joined$group!="gain_minus_loss"]),
            all(is.na(joined$n_min)==(joined$group=="gain_minus_loss")),
            max(abs(joined$value[joined$stage=="P21"]-joined$value[joined$stage=="P7"]-
                    joined$value[joined$stage=="change"]))<1e-8)
  transmute(joined,mode,group,method,coverage,assay,measure=endpoint,stage,value,lo,hi,n_min,n_max)
}
values <- bind_rows(lapply(filters,get_mode))
write_precise(values,file.path(out,"figure_checks.tsv"))

# 2. Both biochemical scores favor the same side. A and B use ordinary
# BS. Every age change compares identical within-screen CpGs at both ages.
a <- values %>% filter(mode=="main",method=="aligned",group %in% c("gain","loss"),stage!="change") %>%
  mutate(direction=if_else(group=="gain",1,-1),x=as.integer(stage=="P21")-0.035*direction,
         label_y=value+0.79*direction,label=sub("-","−",sprintf("%+.2f",value),fixed=TRUE))
b <- values %>% filter(method=="aligned",group=="gain_minus_loss",stage=="change") %>%
  arrange(match(mode,filters)) %>%
  mutate(label=captions,position=rev(seq_along(filters)),is_primary=mode=="main")
print(a)
print(b[c("mode","value","lo","hi")])

# 3. The chemical comparison uses the larger continuous-score model
# on the intersection with all evoC pools. Ages and preparations differ
# between the series, so the points have no connecting lines.
shared <- read.delim(file.path(tables,"shared_ages.tsv"))
components <- shared %>%
  filter(group=="gain",minimum==1L,rule=="slope",effect %in% c("Laas_age","evoC_age"),
         field %in% c("T","M","H")) %>%
  mutate(x=as.integer(effect=="evoC_age")+0.21*(match(field,c("T","M","H"))-2L),
         label_y=hi+0.25,label=sprintf("%.2f",estimate))
stopifnot(nrow(components)==6L,length(unique(components$n_min))==1L,length(unique(components$n_max))==1L)
print(components[c("effect","field","estimate","lo","hi","n_min","n_max")])
write_precise(a,file.path(out,"development_a.tsv"))
write_precise(b,file.path(out,"development_b.tsv"))
write_precise(components,file.path(out,"development_c.tsv"))

# 4. All limits below describe variation over the 19 autosomes. Label
# the two nominal ages and place the estimates on their respective scales.
style <- theme_classic(base_size=11) +
  theme(axis.line=element_line(colour=muted,linewidth=.35),
        axis.text=element_text(colour=navy),axis.title=element_text(colour=navy,size=10),
        panel.grid.major.y=element_line(colour="#D8E1E8",linewidth=.32),
        plot.title=element_text(colour=navy,face="bold",size=11.6,margin=margin(b=12)),
        plot.margin=margin(8,13,8,10),legend.title=element_blank())
left <- ggplot(a,aes(x=x,y=value,colour=group)) +
  geom_hline(yintercept=0,linetype="dashed",colour=muted,linewidth=.32) +
  geom_line(linewidth=.7) +
  geom_errorbar(aes(ymin=lo,ymax=hi),width=.05,linewidth=.5) +
  geom_point(size=2.4) +
  geom_text(aes(y=label_y,label=label,vjust=ifelse(direction>0,0,1)),size=3.25,fontface="bold") +
  annotate("text",x=-.21,y=9.45,label="Normal gain",hjust=0,colour=green,fontface="bold",size=3.4) +
  annotate("text",x=-.21,y=7.8,label="Normal loss",hjust=0,colour=purple,fontface="bold",size=3.4) +
  scale_colour_manual(values=c(gain=green,loss=purple),guide="none") +
  scale_x_continuous(breaks=0:1,labels=c("P7","P21"),limits=c(-.25,1.25),expand=c(0,0)) +
  scale_y_continuous(breaks=seq(-4,10,2),limits=c(-5.4,10.4),expand=c(0,0)) +
  labs(title="A   Difference between strands",x=NULL,y="Favored minus other side (points)") + style

middle <- ggplot(b,aes(y=position,x=value)) +
  geom_vline(xintercept=b$value[b$is_primary],linetype="dotted",colour=muted,linewidth=.45) +
  geom_segment(aes(x=lo,xend=hi,yend=position),colour=blue,linewidth=.72) +
  geom_point(aes(fill=is_primary,size=is_primary),shape=21,colour="white",stroke=.45) +
  scale_fill_manual(values=c("TRUE"=navy,"FALSE"=blue),guide="none") +
  scale_size_manual(values=c("TRUE"=3.2,"FALSE"=2.55),guide="none") +
  scale_x_continuous(limits=c(6.8,14.7),breaks=7:14,expand=c(0,0)) +
  scale_y_continuous(breaks=b$position,labels=b$label,limits=c(.35,11.65),expand=c(0,0)) +
  labs(title="B   Gap change at gains minus losses",x="P21 minus P7 (percentage points)",y=NULL) + style

right <- ggplot(components,aes(x=x,y=estimate,colour=field)) +
  geom_errorbar(aes(ymin=lo,ymax=hi),width=.055,linewidth=.65) +
  geom_point(size=2.65) +
  geom_text(aes(y=label_y,label=label),vjust=0,size=3.15,fontface="bold",show.legend=FALSE) +
  scale_colour_manual(values=c(T=navy,M=red,H=blue),breaks=c("T","M","H"),
                      labels=c("Total","5mCG","5hmCG")) +
  scale_x_continuous(breaks=0:1,labels=c("P7 to P21\nBS and OxBS","P12 to adult\nevoC controls"),
                     limits=c(-.51,1.52),expand=c(0,0)) +
  scale_y_continuous(breaks=0:7,limits=c(0,7.55),expand=c(0,0)) +
  labs(title="C   Sequence association at shared gain sites",x=NULL,
       y="Change in DNMT3A slope (points per SD)") + style +
  theme(legend.position="inside",legend.position.inside=c(.5,.94),legend.direction="horizontal",
        legend.background=element_rect(fill="white",colour=NA),legend.text=element_text(size=9),legend.margin=margin(0,0,0,0))

numbers <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
ranges <- function(d) paste0(numbers(d$n_min[1]),"–",numbers(d$n_max[1]))
notes <- c(
  "A and B use ordinary bisulfite sequencing at CpGs where both reference scores favor the same strand. Separate laboratory controls defined normal gains and losses.",
  sprintf("Across four screens, %s gain and %s loss CpGs have both strands covered. Technical restrictions can change the contributing sites.",
          ranges(filter(a,group=="gain")),ranges(filter(a,group=="loss"))),
  sprintf("C uses %s common gain CpGs and adjusts for the other sequence scores. The two studies used different ages, preparations and chemistries.",ranges(components)),
  "Bars show 95% intervals from leaving out one autosome at a time. They cannot quantify biological variation between mice.")
figure <- left + middle + right + plot_layout(widths=c(1,1.06,1.18)) +
  plot_annotation(title="Strand differences in control DNA change during cerebellar maturation",
       subtitle="P7 precursor-enriched and P21 granule preparations   •   One library per age and chemistry in the granule series",
       caption=paste(notes,collapse="\n"),
       theme=theme(plot.title=element_text(size=18,face="bold",colour=navy,margin=margin(b=9)),
                   plot.subtitle=element_text(size=11,colour=muted,margin=margin(b=17)),
                   plot.caption=element_text(size=9.7,colour=muted,hjust=0,lineheight=1.35,margin=margin(t=15)),
                   plot.margin=margin(18,21,15,21)))
ggsave(file.path(out,"development.pdf"),figure,width=14.5,height=6.15,device=cairo_pdf,bg="white")
ggsave(file.path(out,"development.png"),figure,width=14.5,height=6.15,dpi=170,device=ragg::agg_png,bg="white")
ggsave(file.path(out,"development.svg"),figure,width=14.5,height=6.15,device=svglite::svglite,bg="white")
cat("Saved the development figure and",nrow(values),"audit rows in",out,"\n")
