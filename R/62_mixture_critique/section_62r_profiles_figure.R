# 62_mixture_critique/section_62r_profiles_figure.R
# How do the arm contrasts compare across young, mature and laboratory profiles?
# Unit    A minus B percentage points within one DNA source and common-support choice.
# Inputs  62l chromosome intervals and source levels for the seven-class plus early comparison.
# Outputs 62_mixture_critique/figures/profiles.pdf and .png, tables/plotted.tsv and plotted_pools.tsv.
# From research/R in cleave run   Rscript 62_mixture_critique/section_62r_profiles_figure.R

suppressPackageStartupMessages({library(ggplot2);library(dplyr)})
source("62_mixture_critique/dna_inputs.R")
figures <- Sys.getenv("DNA_REVIEW_FIGURES","62_mixture_critique/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
primary <- function(name) {
  d <- read.delim(file.path(out,name))
  subset(d,mature==7 & !additional & coverage=="five")
}
levels <- primary("laas_levels.tsv")
summary <- primary("laas_summary.tsv")
sources <- c("ctrl","mut","P12","P12mut","P7","P21",seven)
labels <- c("Adult control","Adult mutant","P12 control","P12 mutant","P7 granule precursors",
            "P21 granule nuclei","Granule","Purkinje","Golgi","MLI","MLI Cdh22","Bergmann glia","Oligodendrocytes")
lab <- c("adult_C","adult_M","P12_C","P12_M")
palette <- c(Control="#184C6D",Mutant="#AE382D",Developing="#00765A",Mature="#4F5E6E")
positions <- -c(0,1,2,3,4.6,5.6,7.2:13.2)

# 1. The plotted quantity is within-source A minus B. Reconstruct each
# laboratory mean from the four observed pool contrasts, averaging the
# overlapping assignments on which that pool was held out.
measurements <- list()
for (pct in c(100,10)) {
  d <- levels[levels$pct==pct,]
  ref <- summary[summary$pct==pct,]
  for (i in seq_along(sources)) {
    source <- sources[i]
    estimate <- ref[ref$term==paste0(source,"_D"),]
    a <- mean(d[[source]][d$arm=="A"])
    b <- mean(d[[source]][d$arm=="B"])
    stopifnot(nrow(estimate)==1L,abs(a-b-estimate$value)<1e-8)
    row <- data.frame(pct=pct,source=source,label=labels[i],minimum_A=estimate$n_A,
      minimum_B=estimate$n_B,A=a,B=b,contrast=estimate$value,lower=estimate$low,upper=estimate$high)
    if (i<=4L) {
      digit <- if (i<=2L) 2L else 1L
      hold <- 3L-as.integer(substr(d$screen,digit,digit))
      for (replicate in 1:2) for (sex in c("F","M")) {
        values <- d[[paste0(lab[i],"_",sex)]]
        row[[paste0(sex,replicate)]] <- mean(values[hold==replicate & d$arm=="A"])-
                                          mean(values[hold==replicate & d$arm=="B"])
      }
      stopifnot(abs(mean(as.numeric(row[c("F1","M1","F2","M2")]))-row$contrast)<1e-8)
    }
    measurements[[length(measurements)+1L]] <- row
  }
}
plotted <- bind_rows(measurements)
print(subset(plotted,source %in% c("ctrl","mut","P7","P21","Granule")))
write_precise(plotted,file.path(out,"plotted.tsv"))

# 2. Display the mature range separately for each support. The strongest
# tenth was selected using the other adult batch. A panel with fewer
# supported windows can also have wider genomic intervals.
plotted$group <- rep(c("Control","Mutant","Control","Mutant",rep("Developing",2L),rep("Mature",7L)),2L)
plotted$y <- positions[match(plotted$source,sources)]
plotted$panel <- ifelse(plotted$pct==100,"All selected windows","Strongest tenth in the other batch")
plotted$panel <- paste0(plotted$panel,"\nAt least ",format(plotted$minimum_A,big.mark=",",trim=TRUE),
                        " A and ",format(plotted$minimum_B,big.mark=",",trim=TRUE)," B windows per split")
span <- plotted %>% filter(source %in% seven) %>% group_by(panel) %>%
  summarise(lo=min(contrast),hi=max(contrast),.groups="drop")
pools <- plotted %>% filter(group %in% c("Control","Mutant")) %>%
  tidyr::pivot_longer(c(F1,M1,F2,M2),names_to="pool",values_to="difference") %>%
  mutate(y=y+unname(c(F1=.28,M1=.15,F2=-.15,M2=-.28)[pool]))
write_precise(pools[c("pct","source","pool","difference","y")],file.path(out,"plotted_pools.tsv"))
write_precise(span,file.path(out,"plotted_span.tsv"))
figure <- ggplot(plotted,aes(contrast,y,colour=group))+
  geom_rect(data=span,aes(xmin=lo,xmax=hi,ymin=-Inf,ymax=Inf),fill="#E6EDF1",inherit.aes=FALSE)+
  geom_vline(xintercept=0,linewidth=.4,colour="#7C8F9E")+
  geom_hline(yintercept=-c(3.8,6.4),colour="#CAD4D9",linewidth=.4)+
  geom_segment(aes(x=lower,xend=upper,yend=y),linewidth=.8)+
  geom_point(data=pools,aes(x=difference),size=1.55,shape=1,stroke=.55)+
  geom_point(aes(fill=group),size=2.6,shape=21,colour="white",stroke=.4)+
  geom_text(aes(x=24,label=sprintf("%+.1f",contrast)),hjust=1,size=3)+
  facet_wrap(~panel,nrow=1)+scale_colour_manual(values=palette)+scale_fill_manual(values=palette)+
  scale_x_continuous(limits=c(-55,25),breaks=seq(-50,20,10),expand=expansion(mult=.015))+
  scale_y_continuous(limits=c(-13.95,.8),breaks=positions,labels=labels,expand=expansion(mult=0))+
  labs(title="Two groups of normal-gain windows separate in adult mutant DNA",
    subtitle="A gains H3K4me3 and RING1B. B loses H3K27ac. Each panel uses the same CpGs across all sources.",
    x="A minus B (percentage points of total modified CG)",y=NULL,
    caption=paste("Filled points show means with 95% chromosome intervals. Open circles show individual DNA pools.",
      "The shaded band spans the seven mature classes. Age, purification and chemistry differ across sources.",
      "Laboratory evoC     /     Laas P7 and P21 BS-only data in Methbase     /     Liu adult nuclei",sep="\n"))+
  theme_minimal(base_size=11.5,base_family="DejaVu Sans")+
  theme(text=element_text(colour="#192D3B"),legend.position="none",
    panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
    panel.grid.major.x=element_line(colour="#DCE3E7",linewidth=.3),panel.spacing.x=unit(28,"pt"),
    axis.text=element_text(colour="#192D3B",size=10),axis.title.x=element_text(margin=margin(t=9)),
    strip.text=element_text(hjust=0,face="bold",size=11,lineheight=1.2,margin=margin(b=10,t=8)),
    plot.title=element_text(size=15.5,face="bold",margin=margin(b=8)),
    plot.subtitle=element_text(size=10.4,margin=margin(b=6)),plot.title.position="plot",
    plot.caption.position="plot",plot.caption=element_text(size=9.5,hjust=0,lineheight=1.3,margin=margin(t=14)),
    plot.margin=margin(16,22,15,18))
ggsave(file.path(figures,"profiles.pdf"),figure,width=12.5,height=8.2,device=cairo_pdf,bg="white")
ggsave(file.path(figures,"profiles.png"),figure,width=12.5,height=8.2,dpi=185,bg="white")
cat("Saved the common-site comparison to",figures,"\n")
