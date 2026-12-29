# 51_dyads/section_51o_starting_levels.R
# How much of the 5hmCG sign change follows the difference in the
# control state at the center versus the flanks?
# Unit: a supported summit, a control stratum, or a held-out split.
# Inputs: 51h baseline groups, 51k matching, 51n distance summaries.
# Outputs: 51_dyads/figures/starting_levels.pdf and tables/starting_levels.rds.
# Working directory: research/R
# Rscript 51_dyads/section_51o_starting_levels.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
tables <- "51_dyads/tables"
figures <- "51_dyads/figures"
dir.create(figures,showWarnings=FALSE)
read <- function(name) data.table::fread(file.path(tables,name),data.table=FALSE)
windows <- c(core="#b34728",flank="#286594")
labels <- c(core="Center",flank="Flanks")
bins <- c("0–10","10–25","25–50","50–75","75–90","90–100")
style <- theme_minimal(base_size=10.5)+theme(panel.grid.minor=element_blank(),
    plot.title=element_text(face="bold",size=11.4),plot.margin=margin(6,10,6,7),
    legend.title=element_blank(),legend.position="bottom")
zero <- geom_hline(yintercept=0,linewidth=.45,colour="grey48")

# 1. The distance profile uses the stricter 20 kb mask even at the
# closest sites. Each observed band contributes the same number of
# points for all three chemical measures, but different bands can have
# different contributing elements. Plot the exact midpoint of each band.
radial <- read("distance_summary.tsv.gz") %>%
  filter(panel=="atac_loss",mask=="wide",mode=="locus",hi<=2000,!band %in% c("core","flank")) %>%
  arrange(lo)
print(radial[c("lo","hi","n","n_sites","H","H_lo","H_hi")])
profile <- bind_rows(lapply(c("M","H","S"),function(mark) {
  data.frame(radial[c("band","lo","hi","n","n_sites")],x=(radial$lo+radial$hi)/2,mark,
             delta=radial[[mark]],lower=radial[[paste0(mark,"_lo")]],upper=radial[[paste0(mark,"_hi")]])
}))
palette <- c(M="#b65136",H="#226588",S="#283442")
title <- c(M="5mCG",H="5hmCG",S="Sum")
a <- ggplot(profile,aes(x,delta,colour=mark))+
    annotate("rect",xmin=0,xmax=200,ymin=-Inf,ymax=Inf,fill=windows["core"],alpha=.09)+
    annotate("rect",xmin=500,xmax=2000,ymin=-Inf,ymax=Inf,fill=windows["flank"],alpha=.075)+
    zero+geom_ribbon(aes(ymin=lower,ymax=upper,fill=mark),alpha=.15,colour=NA,show.legend=FALSE)+
    geom_line(linewidth=.65)+geom_point(size=2)+
    scale_colour_manual(values=palette,labels=title,breaks=names(palette))+
    scale_fill_manual(values=palette)+scale_x_continuous(breaks=c(0,200,500,1000,1500,2000))+
    coord_cartesian(xlim=c(0,2000),ylim=c(-4.5,16.2))+
    labs(title="A    Distance from the ATAC summit",y="Mutant − control (points)",x="Distance in bp, both sides combined")+style

# 2. Weight CpGs by their share of each peak's observed sites. Each
# peak contributes total weight one. B and C keep the same bins, with
# the response in C measured by pools outside the binning decision.
baseline <- read("baseline_summary.tsv") %>% filter(panel=="atac_loss",weighting=="locus") %>%
   group_by(window) %>% arrange(low,.by_group=TRUE) %>%
   mutate(index=row_number(),total=sum(weight),percent=100*weight/total,
          bar_x=index+if_else(window=="core",-.185,.185),
          point_x=index+if_else(window=="core",-.055,.055)) %>% ungroup()
stopifnot(all(abs(baseline$total-3782)<1e-5))
print(baseline[c("window","low","high","weight","percent","H")])
axis <- scale_x_continuous(breaks=1:6,labels=bins)
xlab <- "5mCG + 5hmCG in separate controls (%)"
b <- ggplot(baseline,aes(bar_x,percent,fill=window))+
    geom_col(width=.34)+scale_fill_manual(values=windows,labels=labels)+axis+
    scale_y_continuous(labels=scales::label_percent(scale=1))+coord_cartesian(ylim=c(0,64))+
    labs(title="B    Control levels in the two windows",y="CpG share, equal weight per peak",x=xlab)+style
c_plot <- ggplot(baseline,aes(point_x,H,colour=window))+
    zero+geom_line(linewidth=.6)+geom_errorbar(aes(ymin=H_lo,ymax=H_hi),width=.12)+
    geom_point(size=2)+scale_colour_manual(values=windows,labels=labels)+axis+coord_cartesian(ylim=c(-10.5,13.7))+
    labs(title="C    Changes at comparable starting levels",y="5hmCG change (points)",x=xlab)+style

# 3. Match the control distributions, leaving library estimates in
# the original units. Show each split as a point and their mean as
# a short horizontal line. Point spacing is only to reveal overlap.
targets <- data.frame(rule=c("raw","S1","S1","S1"),distribution=c("overlap","overlap","core","flank"),index=1:4)
distribution <- read("matched_splits.tsv.gz") %>%
  filter(panel=="atac_loss",metric=="H",minimum==10) %>%
  inner_join(targets,by=c("rule","distribution"),relationship="many-to-one") %>%
  tidyr::pivot_longer(c(core,flank),names_to="window",values_to="effect") %>%
  group_by(index,window) %>% arrange(test_pair,.by_group=TRUE) %>%
  mutate(at=index+if_else(window=="core",-.17,.17),point=at+seq(-.081,.081,length.out=4)) %>%
  ungroup()
bars <- distribution %>% group_by(index,at,window) %>%
  summarise(low=at[1]-.081*1.35,high=at[1]+.081*1.35,mean=mean(effect),splits=n(),.groups="drop")
stopifnot(all(bars$splits==4))
print(bars)
d <- ggplot(distribution,aes(colour=window))+
    zero+geom_point(aes(point,effect),size=2.4,shape=21,stroke=.7,fill="white")+
    geom_segment(data=bars,aes(x=low,xend=high,y=mean,yend=mean),linewidth=.85)+
    scale_colour_manual(values=windows,labels=labels)+
    scale_x_continuous(breaks=1:4,labels=c("Observed","Common\nsupport","Like center","Like flanks"))+
    coord_cartesian(ylim=c(-4.8,7.9))+
    labs(title="D    Giving both windows the same distribution",x="Control distribution",y="5hmCG change (points)")+style
stopifnot(min(profile$lower)>= -4.5,max(profile$upper)<=16.2,max(baseline$percent)<=64,
   min(baseline$H_lo)>= -10.5,max(baseline$H_hi)<=13.7,all(between(distribution$effect,-4.8,7.9)))
saveRDS(list(profile=profile,baseline=baseline,distribution=distribution,bars=bars),
        file.path(tables,"starting_levels.rds"))
figure <- (a+b)/(c_plot+d)+plot_annotation(
  title="The starting amount of modification helps explain the 5hmCG sign change",
  subtitle="3,782 peaks with lower adult accessibility in mutants. Centers span ±200 bp. Flanks extend from 501 to 2,000 bp.",
  caption=paste("A uses the wider artifact mask. Between 3,003 and 3,622 peaks contribute to each band. Shading shows 95% intervals over four pool pairs.",
    "C shows chromosome intervals. D shows the four overlapping control splits and their mean.",sep="\n"),
  theme=theme(plot.title=element_text(size=15.5,face="bold"),plot.subtitle=element_text(size=11),
            plot.caption=element_text(hjust=0,size=9.8),plot.margin=margin(12,14,12,14)))
ggsave(file.path(figures,"starting_levels.pdf"),figure,device=cairo_pdf,width=12.4,height=8.6)
cat("Saved all four panels in",figures,"\n")
