# 61_state_mixture/section_61am_direction_figure.R
# Why does an exchange toward earlier granule states predict the wrong ATAC direction?
# Unit    One reference state, adult laboratory animal or sensitivity definition.
# Inputs  61ah per-state predictions, individual library ratios and fixed groups.
# Outputs 61_state_mixture/figures/opposite.pdf and .png, tables/figure_opposite_*.tsv.
# From research/R in cleave run   Rscript 61_state_mixture/section_61am_direction_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/figure_labels.R")
out <- "61_state_mixture/tables"
figures <- "61_state_mixture/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read <- function(name) read.delim(file.path(out,name),check.names=FALSE)
profiles <- subset(read("opposite_profiles.tsv.gz"),mode=="main" & !disjoint & !distal &
                    split==11 & ref %in% c("F","M"))
bulk <- subset(read("opposite_libraries.tsv"),mode=="main" & assay=="end" & !disjoint & !distal & split==11)
variants <- subset(read("opposite.tsv"),mode=="main" & assay=="end")
tiles <- subset(read("opposite_source.tsv"),split==11 & !distal & !disjoint & region=="tiles" & assay=="end")
data.table::setDTthreads(1L)

# 1. For each younger state compare the two group means with P63
# independently. Every numerator must decrease and every denominator
# must increase for the proposed equal-signal exchange to have this sign.
levels <- c("P04pro","P07pro","P04diff","P07diff","P14diff","P04mat","P07mat","P14mat")
position <- c(0,1,2.6,3.6,4.6,6.2,7.2,8.2)
normal <- list()
for (key in c("a_vs_adult","b_vs_adult")) for (sex in c("F","M")) {
  d <- profiles[profiles$ref==sex,]
  d <- d[match(levels,d$state),]
  stopifnot(all(if (key=="a_vs_adult") d[[key]]<1 else d[[key]]>1))
  normal[[length(normal)+1L]] <- data.frame(d[c("state","ref","a","b")],relative=d[[key]],series=key)
}
normal <- do.call(rbind,normal)
write_precise(normal,file.path(out,"figure_opposite_normal.tsv"))
normal$x <- position[match(normal$state,levels)]+ifelse(normal$series=="a_vs_adult",-.12,.12)+
  ifelse(normal$ref=="F",-.1,.1)
a <- ggplot(normal,aes(x,relative,colour=series,shape=ref))+
  geom_hline(yintercept=1,linetype=2,colour=soft,linewidth=.45)+
  annotate("text",x=.4,y=1.09,label="P63",size=2.8,colour=soft)+geom_point(size=2.3)+
  annotate("text",x=c(.5,3.6,7.2),y=1.9,label=c("Progenitor","Differentiating","Mature"),
           colour=soft,size=3)+
  scale_colour_manual(values=c(a_vs_adult=atlas_colours[["M"]],b_vs_adult=atlas_colours[["F"]]),
                      labels=c("Numerator","Denominator"))+
  scale_shape_manual(values=c(F=16,M=15),labels=c("Female atlas","Male atlas"))+
  scale_x_continuous(breaks=position,labels=c("P4","P7","P4","P7","P14","P4","P7","P14"),limits=c(-.7,8.9))+
  scale_y_continuous(breaks=c(0,.5,1,1.5),limits=c(0,1.95))+
  labs(title="A    Earlier states lower the ratio",y="Normal accessibility relative to P63",
       x="Postnatal day")+
  atac_theme+theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour=grid,linewidth=.3),
                   legend.box="vertical",legend.spacing.y=unit(0,"pt"))

# 2. Show the actual 12 uncentered log2 ratios and both independent
# collection differences. The points do not represent paired animals.
stopifnot(nrow(bulk)==1L)
signal <- as.numeric(bulk[bulk_names])
fit <- library_effect(signal)
print(fit)
write_precise(bulk,file.path(out,"figure_opposite_libraries.tsv"))
animals <- data.frame(sample=bulk_names,ratio=signal,batch=batch,gt=ifelse(mutant,"Mutant","Control"),
                      center=2*as.integer(batch=="July")+(as.integer(mutant)-.5)*.65)
animals$x <- animals$center+c(-.16,0,.16)
animals$mean <- ave(animals$ratio,animals$center,FUN=mean)
write_precise(animals,file.path(out,"figure_opposite_points.tsv"))
means <- unique(animals[c("gt","mean","center")])
b <- ggplot(animals,aes(x,ratio,colour=gt))+
  geom_vline(xintercept=1,colour=grid,linewidth=.4)+
  geom_segment(data=means,aes(x=center-.25,xend=center+.25,y=mean,yend=mean),linewidth=.8)+
  geom_point(size=2.55)+
  annotate("text",x=c(0,2),y=2.135,label=sprintf("%+.2f",c(fit$march,fit$july)),size=3.3,
           colour=ink,fontface="bold")+
  scale_x_continuous(breaks=c(0,2),labels=c("March","July"),limits=c(-.85,2.85))+
  scale_y_continuous(limits=c(.67,2.25))+scale_colour_manual(values=genotype_colours)+
  labs(title="B    Mutant ratios are higher",x=NULL,y="ATAC log₂ ratio per preparation")+
  atac_theme+theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour=grid,linewidth=.3))

# 3. Include the full original 500 bp tile population as well as the
# narrower matched definitions. Each interval conditions on the fixed groups.
tests <- list(subset(variants,split==11 & !distal & !disjoint),subset(variants,split==11 & distal & !disjoint),
              subset(variants,split==22 & !distal & !disjoint),subset(variants,split==11 & !distal & disjoint),tiles)
stopifnot(all(vapply(tests,nrow,0L)==1L))
sensitivity <- as.data.frame(data.table::rbindlist(tests,fill=TRUE,use.names=TRUE))
sensitivity$label <- c("Atlas match","Distal","Other DNA half","Exclusive labels","All source tiles")
stopifnot(abs(sensitivity$effect[1]-fit$effect)<1e-9)
write_precise(sensitivity,file.path(out,"figure_opposite_sensitivity.tsv"))
sensitivity$y <- 4:0
c <- ggplot(sensitivity,aes(effect,y))+
  geom_vline(xintercept=0,colour=soft,linetype=2,linewidth=.4)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.8,colour=ink)+geom_point(size=2.2,colour=ink)+
  geom_text(aes(x=1.24,label=sprintf("%+.2f",effect)),size=3,hjust=1,colour=ink)+
  scale_x_continuous(limits=c(-.05,1.26),breaks=seq(0,1,.25))+
  scale_y_continuous(limits=c(-.45,4.45),breaks=4:0,labels=sensitivity$label)+
  labs(title="C    The sign persists",x="Mutant − control log₂ ratio",y=NULL)+atac_theme
figure <- (a+b+c)+plot_layout(widths=c(1.3,.84,1.1))+plot_annotation(
  title="An earlier granule profile predicts the opposite ATAC change",
  subtitle=paste0("Numerator    ",sensitivity$n_a[1],
    " elements with normal CG modification loss and mutant H3K4me3 and RING1B increases.\n",
    "Denominator    ",format(sensitivity$n_b[1],big.mark=","),
    " elements with normal CG modification gain and mutant H3K27ac loss."),
  caption="Exploratory comparison. Lines in C give 95% library intervals. These measurements describe signal replacement and cannot establish cell counts.",
  theme=heading)
ggsave(file.path(figures,"opposite.pdf"),figure,width=14.6,height=5.5,device=cairo_pdf,bg="white")
ggsave(file.path(figures,"opposite.png"),figure,width=14.6,height=5.5,dpi=175,bg="white")
cat("Saved the normal and observed directions to",figures,"\n")
