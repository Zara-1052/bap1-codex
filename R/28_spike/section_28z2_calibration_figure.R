# 28_spike/section_28z2_calibration_figure.R
# How does between-date spread compare with the proposed 10–15%
# H2AK119ub rise? This is a new display of the existing estimates.
# Unit: one reaction, one within-date change or one 95% interval.
# Inputs: the library counts and comparisons saved by 28v.
# Outputs: figures/calibration.pdf and tables/plots/ positions.
# Working directory: research/R
# Rscript 28_spike/section_28z2_calibration_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
base <- "28_spike/tables"
folder <- file.path(base,"expansion")
points <- file.path(base,"plots")
fig <- "28_spike/figures"
dir.create(points,showWarnings=FALSE)
dir.create(fig,showWarnings=FALSE)
read <- function(name) fread(file.path(folder,paste0(name,".tsv")))
sites <- read("per_library_log2")
dates <- read("date_differences")
units <- read("contrasts")
fit <- read("genotype_fit_date_adjusted")
blue <- "#235E9B"
red <- "#C25A2B"
green <- "#007B69"
plain <- theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
  plot.title=element_text(size=12,face="bold"),legend.position="bottom",legend.title=element_blank())

# 28z2.1  Show each reaction and its within-date denominator ----
# The 20-library panel contains six dates. The two marks do not
# share dates. Plot each library once, including the disputed control.
sites[,day:=paste(collection_date,mark)]
days <- rev(unique(sites[order(collection_date),day]))
sites[,y:=match(day,days)+ifelse(genotype=="ctrl",.14,-.14)]
# Use a fixed vertical separation so close reactions remain visible.
sites[,y:=y+.12*(seq_len(.N)-(.N+1)/2),by=.(day,genotype)]
sites[,x:=log2_mouse_over_ecoli]
a <- ggplot(sites,aes(x,y,colour=genotype,shape=genotype))+
  geom_point(size=2.8)+scale_colour_manual(values=c(ctrl=blue,mut=red),labels=c("Control","Mutant"))+
  scale_shape_manual(values=c(ctrl=16,mut=17),labels=c("Control","Mutant"))+
  scale_y_continuous(breaks=seq_along(days),labels=days,expand=expansion(add=.55))+
  labs(title="A   Mouse yield per E. coli pair",x="Log2 ratio in each reaction",y=NULL)+plain

# 28z2.2  Treat the date as the independent unit first ----
# The same data also enter the post hoc suffix-pair and library
# regressions. The bars describe their separate t-based intervals.
models <- rbind(units[,.(mark,unit,mean,lo,hi)],fit[,.(mark,unit="date_adjusted_model",
                 mean=genotype_log2,lo,hi)])
models[,y:=match(unit,c("date_adjusted_model","suffix_pair","date"))+ifelse(mark=="H2AK119ub",4,0)]
dates[,y:=ifelse(mark=="H2AK119ub",7,3)-.22]
dates[mark=="H3K27me1",y:=y+.14*(seq_len(.N)-(.N+1)/2)]
regions <- data.table(low=log2(1.10),high=log2(1.15),bottom=4.5,top=7.5)
ticks <- paste(rep(c("Library fit","Suffix pairs","Date mean"),2),rep(c("H3K27me1","H2AK119ub"),each=3))
b <- ggplot(models,aes(mean,y))+
   geom_rect(data=regions,aes(xmin=low,xmax=high,ymin=bottom,ymax=top),inherit.aes=FALSE,
             fill="#F9DFB2",colour=NA)+
   geom_vline(xintercept=0,colour="#616874",linewidth=.5)+
   geom_segment(aes(x=lo,xend=hi,yend=y),colour=blue,linewidth=.8)+
   geom_point(colour=blue,size=3)+
   geom_point(data=dates,aes(x=diff_log2_mut_minus_ctrl,y=y),inherit.aes=FALSE,
              colour=green,shape=18,size=2.9)+
   scale_y_continuous(breaks=c(1:3,5:7),labels=ticks)+
   labs(title="B   Mutant minus control",x="Log2 difference and 95% interval",y=NULL)+plain

write_precise(sites,file.path(points,"library_points.tsv"))
write_precise(models,file.path(points,"intervals.tsv"))
write_precise(dates,file.path(points,"individual_dates.tsv"))
write_precise(regions,file.path(points,"target.tsv"))
plot <- a+b+plot_annotation(title="Can the E. coli fraction calibrate a change in mouse yield?",
     caption=paste("The band marks a 10–15% increase in H2AK119ub. Green diamonds show individual dates.",
                   "Each mark uses the same libraries in all three comparisons. Equal calibration input remains unverified.",sep="\n"),
     theme=theme(plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0,size=9)))
for (ext in c("pdf","png")) ggsave(file.path(fig,paste0("calibration.",ext)),plot,width=12,height=5.6,dpi=180,
                     device=if (ext=="pdf") cairo_pdf else "png")
cat("Saved calibration display in",fig,"and panel tables in",points,"\n")
