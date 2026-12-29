# 58_evoc/section_58h_strand_figure.R
# How does the observed strand difference develop, and which side changes in adults?
# Unit: a mean over selected CpGs in one of four pool pairs at each age.
# Inputs: 58g rates, per-assignment estimates and support.
# Outputs: 58_evoc/figures/{figure_chemistry,points,means}.tsv and chemistry.pdf, chemistry.png
# Working directory: research/R
# Rscript 58_evoc/section_58h_strand_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "58_evoc/tables"
figures <- "58_evoc/figures"
dir.create(figures,showWarnings=FALSE)
read_rate <- function(file) data.table::fread(file.path(tables,paste0(file,".tsv.gz")),data.table=FALSE)
rates <- read_rate("rates")
support <- read_rate("rates_support")
observed <- read_rate("rates_by_screen")
ages <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
pairs <- c("M1","M2","F1","F2")
ink <- "#1b293a"
mutant_colours <- c(ctrl="#18608a",mut="#b7462f")
strand_colours <- c(favored="#00635a",other="#9d5510")

# 1. The first three panels and the last use common evoC coverage.
# The adult assay comparison further requires EM on both strands.
gap <- rates %>% filter(group=="gain",rule=="all1",side=="gap",effect %in% ages,
          method %in% c("strong","aligned","opposed"),chemical %in% c("T","M","H"))
change <- rates %>% filter(group=="gain",rule=="joint1",method=="strong",effect=="adult",
          side %in% c("favored","other","gap"),chemical %in% c("T","M","H","EM","untyped"))
sizes <- support %>% group_by(group,rule,method) %>%
         summarise(min_n=min(sites),max_n=max(sites),n=n(),least=min(fewest_after_omit),.groups="drop")
values <- left_join(bind_rows(gap,change),sizes,by=c("group","rule","method"),relationship="many-to-one")
stopifnot(nrow(gap)==36L,nrow(change)==15L,all(values$n==8L),all(values$least>100L))
values <- select(values,-n,-least)
print(values %>% filter(rule=="joint1") %>% select(chemical,side,value,pool_lo,pool_hi,min_n,max_n))

# 2. Recalculate the four points from the individual assignments.
# For example, an adult point averages the two P12 selection suffixes.
for (i in seq_len(nrow(values))) {
  row <- values[i, ]
  d <- observed[observed$group==row$group & observed$method==row$method &
       observed$rule==row$rule & observed$effect==row$effect & observed$chemical==row$chemical, ]
  screen <- if (startsWith(row$effect,"P12")) d$screen%/%10 else d$screen%%10
  pair <- paste0(d$sex,3L-screen)
  means <- tapply(d[[row$side]],pair,mean)[pairs]
  stopifnot(nrow(d)==8L,all(table(pair)==2L),max(abs(means-unlist(row[pairs])))<1e-8,
            abs(row$value-mean(means))<1e-8)
}
for (side in c("favored","other","gap")) {
  d <- change[change$side==side, ]
  stopifnot(abs(d$value[d$chemical=="T"]-sum(d$value[d$chemical %in% c("M","H","untyped")]))<1e-8)
}
write_precise(values,file.path(figures,"figure_chemistry.tsv"))

# 3. Put the four physical pairs in a fixed left-to-right order.
# Labels sit outside the observed range, or outside the pool interval
# for D. Mean bars retain the same center as the points.
results <- read.delim(file.path(figures,"figure_chemistry.tsv"))
results$genotype <- sub("^.*_","",results$effect)
results$age <- sub("_.*$","",results$effect)
trajectory <- results %>% filter(rule=="all1",method=="strong") %>%
    mutate(panel=c(T="A",M="B",H="C")[chemical],series=genotype,spread=.075,
           center=as.integer(age=="adult")+if_else(series=="ctrl",-.134,.134),
           label_y=if_else(series=="mut",pmin(M1,M2,F1,F2)-.31,pmax(M1,M2,F1,F2)+.38),
           align=if_else(series=="mut",1,0))
joint <- results %>% filter(rule=="joint1",side!="gap",chemical!="untyped") %>%
    mutate(panel="D",series=side,spread=.088,
           center=match(chemical,c("T","EM","M","H"))-1+if_else(series=="favored",-.16,.16),
           label_y=if_else(value>.45,pool_hi+.11,pool_lo-.17),align=if_else(value>.45,0,1))
context <- results %>% filter(rule=="all1",age=="adult",chemical=="M") %>%
    mutate(panel="E",series=genotype,spread=.089,
           center=match(method,c("aligned","strong","opposed"))-1+if_else(series=="ctrl",-.154,.154),
           label_y=if_else(value>0,pmax(M1,M2,F1,F2)+.45,pmin(M1,M2,F1,F2)-.43),
           align=if_else(value>0,0,1))
means <- bind_rows(trajectory,joint,context) %>%
     mutate(label=sub("-","−",sprintf("%+.2f",value),fixed=TRUE))
points <- bind_rows(lapply(seq_along(pairs),function(j) {
  data.frame(panel=means$panel,series=means$series,pair=pairs[j],sex=substr(pairs[j],1,1),
             x=means$center+seq(-1,1,length.out=4)[j]*means$spread,y=means[[pairs[j]]])
}))
write_precise(means,file.path(figures,"means.tsv"))
write_precise(points,file.path(figures,"points.tsv"))

# 4. Inspect a single trajectory first. Thin lines connect group
# averages at ages sampled from different animals. Only D uses intervals.
dots <- read.delim(file.path(figures,"points.tsv"))
bars <- read.delim(file.path(figures,"means.tsv"),colClasses=c(label="character"))
plot_pools <- function(letter,title,xticks,xlabels,xlim,ylim,yticks,ylabel) {
  p <- dots[dots$panel==letter, ]
  b <- bars[bars$panel==letter, ]
  palette <- if (letter=="D") strand_colours else mutant_colours
  g <- ggplot()+geom_hline(yintercept=0,colour="#526678",linetype=2,linewidth=.45)
  if (letter %in% c("A","B","C"))
    g <- g+geom_line(data=b,aes(center,value,colour=series),linewidth=.68,alpha=.85)
  if (letter=="D")
    g <- g+geom_linerange(data=b,aes(center,ymin=pool_lo,ymax=pool_hi,colour=series),linewidth=.6)
  g <- g+geom_segment(data=b,aes(x=center-1.45*spread,xend=center+1.45*spread,
                 y=value,yend=value,colour=series),linewidth=.95)+
    geom_point(data=p,aes(x,y,shape=sex,fill=series),size=2.8,stroke=.35,colour="white")+
    geom_text(data=b,aes(center,label_y,label=label,colour=series,vjust=align),fontface="bold",size=3.5)+
    scale_x_continuous(breaks=xticks,labels=xlabels)+scale_y_continuous(breaks=yticks)+
    coord_cartesian(xlim=xlim,ylim=ylim,expand=FALSE)+
    scale_shape_manual(values=c(M=21,F=22),guide="none")+
    scale_fill_manual(values=palette,guide="none")+
    scale_colour_manual(values=palette,name=NULL,breaks=names(palette),
        labels=if (letter=="D") c("Favored","Other") else c("Control","Bap1 mutant"))+
    labs(title=paste(letter," ",title),y=ylabel,x=NULL)+
    theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
          axis.text=element_text(colour=ink),axis.title.y=element_text(size=10.5,margin=margin(r=7)),
          plot.margin=margin(9,14,9,10),plot.title=element_text(face="bold",size=12.4,colour=ink,margin=margin(b=10)),
          legend.position="none")
  if (letter %in% c("B","D")) g <- g+theme(legend.position="inside",legend.justification=c(0,1),
          legend.position.inside=c(0,.995),legend.margin=margin(0,0,0,0),
          legend.direction=if (letter=="D") "horizontal" else "vertical",legend.text=element_text(size=9))
  g
}
age_panel <- function(letter,name) plot_pools(letter,name,0:1,c("P12","Adult"),c(-.51,1.51),
             c(-2.75,9.95),seq(-2,8,2),if (letter=="A") "Favored − other strand (points)" else NULL)
A <- age_panel("A","Total modified CG")
print(trajectory[trajectory$panel=="A",c("effect","value",pairs)])
B <- age_panel("B","5mCG")
C <- age_panel("C","5hmCG")
D <- plot_pools("D","Most of the adult decrease is on one strand",0:3,
       c("Total\nevoC","Total\nEM-seq","5mCG\nevoC","5hmCG\nevoC"),c(-.53,3.53),c(-4.45,2.35),-4:2,
       "Adult mutant − control (points)")
numbers <- context$min_n[match(c("aligned","strong","opposed"),context$method)]
labels <- paste0(c("Same side","Strong preference","Opposite sides"),"\n≥",format(numbers,big.mark=",",trim=TRUE)," CpGs")
E <- plot_pools("E","The sign of the 5mCG gap depends on sequence",0:2,labels,c(-.49,2.49),c(-6.5,10),
       seq(-6,10,2),"Adult 5mCG gap (points)")
subtitle <- sprintf(paste0("Cerebellar evoC at sites of normal CG gain    •    Four pools per genotype and age    •    ",
       "%s–%s strongly oriented CpGs per selection"),format(trajectory$min_n[1],big.mark=","),
       format(trajectory$max_n[1],big.mark=","))
caption <- paste(
  "The favored side has the higher DNMT3A score. Strong preference requires a difference ≥2 SD. Circles show male pools and squares female pools.",
  sprintf("A–C use common sites across ages. D shows four paired changes and 95%% t intervals on ≥%s sites also covered by EM-seq.",format(min(joint$min_n),big.mark=",")),
  "E compares the sides favored by DNMT3A and TET (differences ≥1 and ≥0.5 SD). Both groups can overlap the strong set.",
  "Differences are in percentage points. The assays cannot link the two strands of an original duplex.",sep="\n")
figure <- ((A+B+C)/(D+E))+plot_annotation(
   title="Bap1 mutants develop a smaller difference between the two strands of a CpG",
   subtitle=subtitle,caption=caption,
   theme=theme(plot.title=element_text(size=18.5,face="bold",colour=ink),
     plot.subtitle=element_text(size=11.3,colour="#526678",margin=margin(b=9)),
     plot.caption=element_text(size=10.1,colour="#526678",lineheight=1.25,hjust=0,margin=margin(t=15)),
     plot.margin=margin(18,18,18,18)))
ggsave(file.path(figures,"chemistry.pdf"),figure,width=13.4,height=9.2,device=cairo_pdf)
ggsave(file.path(figures,"chemistry.png"),figure,width=13.4,height=9.2,dpi=160)
cat("Saved",nrow(points),"pool observations and five panels in",figures,"\n")
