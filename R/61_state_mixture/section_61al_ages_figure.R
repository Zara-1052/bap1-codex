# 61_state_mixture/section_61al_ages_figure.R
# Which younger granule program is favored in adult ATAC?
# Unit    A marker definition, held-out reference profile, animal or weighting rule.
# Inputs  61w,y marker tables, 61ae matched nuclei and 61ag2 reassignment summary.
# Outputs 61_state_mixture/figures/ages.pdf and .png, tables/figure_age_*.tsv.
# From research/R in cleave run   Rscript 61_state_mixture/section_61al_ages_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/figure_labels.R")
out <- "61_state_mixture/tables"
figures <- "61_state_mixture/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read <- function(name) read.delim(file.path(out,name),check.names=FALSE)
markers <- subset(read("age_markers.tsv.gz"),assay=="end" & subset=="all" & bulk_test=="all")
direct <- subset(read("age_direct.tsv.gz"),assay=="end" & region=="main" & rule=="main" & bulk_test=="all")
profiles <- subset(read("age_direct_profiles.tsv.gz"),role=="test")
libraries <- subset(read("age_direct_libraries.tsv.gz"),assay=="end")
cells <- subset(read("cell_reselection.tsv"),bulk_test=="all")
shuffle <- read("reassigned_summary.tsv")
data.table::setDTthreads(1L)

# 1. Published markers depend on neither selection series, so they
# appear once. All other definitions have one estimate per atlas direction.
choices <- data.frame(step=c(rep(c("P14mat","P14diff"),each=3L),"P04P07diff"),
  method=c(rep(c("rank500","published","conditional"),2),"conditional"),
  y=c(6.6,5.6,4.6,3.3,2.3,1.3,0),
  label=c("P14 mature, extreme ranks","P14 mature, published","P14 mature, adjusted",
          "P14 diff., extreme ranks","P14 diff., published","P14 diff., adjusted","P4–7 diff., adjusted"))
definitions <- do.call(rbind,lapply(seq_len(nrow(choices)),function(i) {
  keep <- markers$step==choices$step[i] & markers$method==choices$method[i]
  markers[keep & (markers$method!="published" | markers$train=="F"),]
}))
write_precise(definitions,file.path(out,"figure_age_definitions.tsv"))
definitions$arm <- ifelse(definitions$method=="published","Published",definitions$train)
definitions$y <- choices$y[match(paste(definitions$step,definitions$method),paste(choices$step,choices$method))]+
  c(F=.105,M=-.105,Published=0)[definitions$arm]*1.45
print(definitions[c("step","method","arm","effect","lo","hi")])
a <- ggplot(definitions,aes(effect,y,colour=arm,shape=arm))+
  geom_vline(xintercept=0,colour=soft,linetype=2,linewidth=.35)+
  geom_hline(yintercept=c(3.95,.65),colour=grid,linewidth=.35)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.75)+geom_point(size=2)+
  scale_colour_manual(values=c(atlas_colours,Published=ink),labels=c(atlas_labels,Published="Published labels"))+
  scale_shape_manual(values=c(F=16,M=15,Published=18),labels=c(atlas_labels,Published="Published labels"))+
  scale_y_continuous(breaks=choices$y,labels=choices$label,limits=c(-.6,7.15))+
  scale_x_continuous(limits=c(-.24,.9),breaks=seq(-.2,.8,.2))+
  labs(title="A    Marker choice changes the apparent direction",x="Adult mutant − control log₂ ATAC ratio",y=NULL)+
  atac_theme

# 2. Center the normal high/low ratio on P63 in the same test series.
# Separate chronological age from the program used to identify the cells.
labels <- c("P04pro","P07pro","P04diff","P07diff","P14diff","P04mat","P07mat","P14mat","P63mat")
position <- c(0,1,2.7,3.7,4.7,6.4,7.4,8.4,9.4)
data <- do.call(rbind,lapply(c("F","M"),function(arm) {
  selected <- subset(direct,group=="P04P07diff" & train==arm)
  d <- profiles[profiles$fit_id==selected$fit_id,]
  d <- d[match(labels,d$state),]
  d$relative <- d$ratio-d$ratio[d$state=="P63mat"]
  data.frame(d,train=arm,ref=selected$normal_test)
}))
write_precise(data,file.path(out,"figure_age_normal.tsv"))
data$x <- position[match(data$state,labels)]+ifelse(data$train=="F",.105,-.105)
b <- ggplot(data,aes(x,relative,shape=train,colour=train))+
  annotate("rect",xmin=2.05,xmax=5.37,ymin=-Inf,ymax=Inf,fill="#ECF5F2")+
  geom_hline(yintercept=0,colour=soft,linetype=2,linewidth=.35)+geom_point(size=2.5)+
  annotate("text",x=c(.5,3.7,7.9),y=.775,label=c("Progenitor","Differentiating","Mature"),
           colour=soft,size=3.05)+
  scale_colour_manual(values=atlas_colours,labels=atlas_labels)+
  scale_shape_manual(values=c(F=16,M=15),labels=atlas_labels)+
  scale_x_continuous(breaks=position,labels=c("P4","P7","P4","P7","P14","P4","P7","P14","P63"),
                     limits=c(-.65,10.05))+
  scale_y_continuous(limits=c(-.86,.84))+
  labs(title="B    The normal reference separates P4–7 from P14",
       x="Postnatal day",y="Normal log₂ ratio relative to P63")+
  atac_theme+theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour=grid,linewidth=.3))

# 3. Center on controls only after calculating each animal's ratio.
examples <- list()
for (key in c("P04P07diff","P04P07mat")) for (arm in c("F","M")) {
  row <- subset(direct,group==key & train==arm)
  v <- as.numeric(libraries[libraries$fit_id==row$fit_id,bulk_names])
  stopifnot(abs(library_effect(v)$effect-row$effect)<1e-9)
  center <- mean(v[!mutant])
  examples[[length(examples)+1L]] <- data.frame(group=key,train=arm,sample=bulk_names,
    control_mean=center,ratio=v,centered=v-center)
}
examples <- do.call(rbind,examples)
write_precise(examples,file.path(out,"figure_age_libraries.tsv"))
animals <- sample_layout(examples,rep(3:0,each=12L))
means <- unique(animals[c("gt","mean","middle")])
c <- ggplot(animals,aes(centered,y,colour=gt))+
  geom_hline(yintercept=1.5,colour=grid,linewidth=.4)+
  geom_vline(xintercept=0,colour=soft,linetype=2,linewidth=.35)+
  geom_segment(data=means,aes(x=mean,xend=mean,y=middle-.21,yend=middle+.21),linewidth=.8)+
  geom_point(aes(shape=month),size=2.2,stroke=.9)+
  scale_colour_manual(values=genotype_colours)+
  scale_shape_manual(values=c(March=16,July=5),breaks=c("March","July"))+
  scale_y_continuous(breaks=3:0,labels=paste(rep(c("Differentiating","Mature"),each=2L),
    c("F selects","M selects"),sep=", "),limits=c(-.5,3.5))+
  scale_x_continuous(limits=c(-.165,.26),breaks=(-3:5)/20,labels=function(x) sprintf("%.2f",x))+
  labs(title="C    Adult ATAC favors earlier differentiating sites",
       x="P4–7 / P14 log₂ ratio minus the control mean",y=NULL)+atac_theme

# 4. The shaded ranges describe random reassignments of cell weights.
# The thin confidence intervals describe variation across adult preparations.
methods <- c("equal","depth","time","time_depth")
points <- do.call(rbind,lapply(methods,function(key) cells[cells$mode==key,]))
write_precise(points,file.path(out,"figure_age_cells.tsv"))
points$y <- rep(3:0,each=2L)+ifelse(points$train=="F",.105,-.105)*1.5
shuffle$y <- points$y[match(paste(shuffle$rule,shuffle$train),paste(points$mode,points$train))]
write_precise(shuffle,file.path(out,"figure_age_shuffle.tsv"))
d <- ggplot(points,aes(effect,y,colour=train,shape=train))+
  geom_rect(data=shuffle,aes(xmin=p025,xmax=p975,ymin=y-.1,ymax=y+.1),fill=light_range,inherit.aes=FALSE)+
  geom_vline(xintercept=0,colour=soft,linetype=2,linewidth=.35)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.75)+geom_point(size=2.2)+
  scale_colour_manual(values=atlas_colours,labels=atlas_labels)+
  scale_shape_manual(values=c(F=16,M=15),labels=atlas_labels)+
  scale_x_continuous(limits=c(-.015,.20),breaks=seq(0,.20,.05))+
  scale_y_continuous(breaks=3:0,labels=c("Equal nucleus weights","Match fragment count","Match pseudotime",
                                      "Match both"),limits=c(-.57,3.57))+
  labs(title="D    Pseudotime matching weakens the distinction",
       x="Adult mutant − control log₂ P4–7 / P14 ratio",y=NULL)+atac_theme
figure <- (a+b)/(c+d)+plot_annotation(
  title="Granule markers depend on the age and cell-state comparison",
  subtitle="Six male adult ATAC libraries per genotype. F and M denote the female and male atlas series. Diff. denotes differentiating cells.",
  caption="Intervals in A and D reflect library variation. Shading in D spans the middle 95% of 99 within-stratum reassignments of reference weights.",
  theme=heading)
ggsave(file.path(figures,"ages.pdf"),figure,width=14.5,height=9.2,device=cairo_pdf,bg="white")
ggsave(file.path(figures,"ages.png"),figure,width=14.5,height=9.2,dpi=175,bg="white")
cat("Saved age comparisons to",figures,"\n")
