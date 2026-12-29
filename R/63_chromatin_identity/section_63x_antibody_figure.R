# 63_chromatin_identity/section_63x_antibody_figure.R
# How much does the reciprocal antibody assignment matter for early long-gene differences?
# Unit    One early library on the left, one panel contrast across libraries on the right.
# Inputs  63p promoter counts and 19q externally balanced contrasts at 100 kb.
# Outputs 63_chromatin_identity/figures/early_assignment.pdf and profiles/plot_*.tsv.
# From research/R in cleave run   Rscript 63_chromatin_identity/section_63x_antibody_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
out <- "63_chromatin_identity/profiles"
figures <- "63_chromatin_identity/figures"
dir.create(figures,showWarnings=FALSE)
counts <- read.delim(file.path(out,"promoter_counts.tsv"))
panels <- read.delim("19_long_genes/identity/panel_effects.tsv.gz")
colors <- c("H2A.Zac"="#9D476A","H2A.Zub"="#196986")
suspects <- c("H2AZac_early_mut3","H2AZub_early_mut2")

# 1. The chromatin study included five early mutants per antibody.
# Mark each by its recorded identity and join chromosomes by file.
chr19 <- counts %>% filter(source=="primary",chrom=="chr19",grepl("^H2AZ(ac|ub)_early",library)) %>%
  transmute(library,track=if_else(startsWith(library,"H2AZac"),"H2A.Zac","H2A.Zub"),
            share19=100*inside/n,fragments19=n)
chr11 <- counts %>% filter(source=="primary",chrom=="chr11") %>%
  transmute(library,share11=100*inside/n,fragments11=n)
scatter <- left_join(chr19,chr11,by="library",relationship="one-to-one") %>%
  mutate(suspect=library %in% suspects,
         annotation=case_when(library==suspects[1] ~ "Zac mutant 3",library==suspects[2] ~ "Zub mutant 2"))
stopifnot(nrow(scatter)==18L,!anyNA(scatter$share11))
write_precise(scatter,file.path(out,"plot_promoters.tsv"))
print(filter(scatter,suspect))

# 2. The long-gene study used four early mutants per antibody. The
# alternative with three mutants retains all four controls. Show one
# continuous contrast with Welch intervals and a common zero.
intervals <- panels %>% filter(tag=="lab100",design=="external") %>%
  transmute(track=if_else(metric=="zac","H2A.Zac","H2A.Zub"),version,
            assigned=factor(version,levels=c("exclude","exchange","recorded"),
              labels=c("Omit both","Exchange","Recorded")),estimate,lo,hi,n_ctrl,n_mut,p_perm)
print(intervals)
write_precise(intervals,file.path(out,"plot_intervals.tsv"))
theme_panel <- theme_minimal(base_size=11)+theme(plot.title=element_text(face="bold",size=12),
  plot.subtitle=element_text(size=10,color="grey30"),panel.grid.minor=element_blank(),
  legend.position="none",strip.text=element_text(face="bold"),axis.title=element_text(size=10))
a <- ggplot(scatter,aes(share19,share11,color=track))+
  geom_point(size=2.9,alpha=.87)+
  geom_point(data=filter(scatter,suspect),shape=21,stroke=.9,size=4.9,color="#233044")+
  geom_text(data=filter(scatter,suspect),aes(label=annotation),nudge_y=-3.4,
            size=3.2,fontface="bold")+
  scale_color_manual(values=colors)+
  scale_x_continuous(limits=c(4,39),breaks=seq(5,35,5))+
  scale_y_continuous(limits=c(9,43),breaks=seq(10,40,5))+
  labs(title="A   Two profiles cross antibody groups",subtitle="Nine libraries per modification, colored by file label",
       x="Near gene starts on chr19 (%)",y="Near transcript starts on chr11 (%)")+theme_panel
b <- ggplot(intervals,aes(estimate,assigned,color=track))+
  geom_vline(xintercept=0,color="#778192",linetype=2)+
  geom_segment(aes(x=lo,xend=hi,yend=assigned),linewidth=.8)+geom_point(size=3)+
  facet_wrap(~track,ncol=1)+scale_color_manual(values=colors)+
  labs(title="B   Every panel interval includes zero",subtitle="Early mutant-minus-control differences with 95% intervals",
       x="Brd4-only minus Etv1-only (log2 signal)",y=NULL)+theme_panel
figure <- a+b+plot_layout(widths=c(1,1.05))+
  plot_annotation(title="Early H2A.Z antibody assignments and the long-gene comparison",
    caption=paste("The highlighted labels are reciprocal outliers on two chromosomes.",
                  "The long-gene analysis uses four mutants per mark before omission."),
    theme=theme(plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0,size=9)))
path <- file.path(figures,"early_assignment.pdf")
ggsave(path,figure,device=cairo_pdf,width=11,height=5.5)
cat("Saved",path,"\n")
