# 29_residue/section_29re25_three_mark_figure.R
# What supports the association between intragenic histone changes and adult RNA decreases?
# Unit    a gene combination, library or weighted arm change
# Inputs  29re24 figure data only
# Outputs 29_residue/figures/ three_marks.pdf and three_marks.png
# From research/R in mariner_env run
# Rscript 29_residue/section_29re25_three_mark_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
base <- "29_residue/tables/residue_plot_"
previous <- Sys.getenv("BAP1_THREE_MARK_LAYOUT","revised")=="initial"
out <- if (previous) "29_residue/historical" else "29_residue/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rates <- fread(paste0(base,"combinations.tsv"))
symbols <- fread(paste0(base,"symbols.tsv"))
libraries <- fread(paste0(base,"samples.tsv"))
positions <- fread(paste0(base,"locations.tsv"))
additional <- fread(paste0(base,"increment.tsv"))
ink <- "#17293B"
quiet <- "#46586C"
plum <- "#86345F"
blue <- "#1B6D80"
pale <- "#DAE4ED"
style <- theme_minimal(base_size=12,base_family="DejaVu Sans") +
   theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),
         axis.title=element_text(size=10.5),plot.title=element_text(face="bold",size=13),
         plot.subtitle=element_text(colour=quiet,size=10.4,margin=margin(b=12)),
         plot.title.position="plot",panel.grid.minor=element_blank(),
         panel.grid.major=element_line(colour=pale,linewidth=.4),
         legend.title=element_blank(),legend.position="top",legend.justification="left",
         legend.text=element_text(size=10),plot.margin=margin(12,16,12,12))

# 29re25.1  Read the eight first-assignment status combinations ----
# Filled circles indicate the direction and threshold were
# confirmed in both sets. Open circles include weak, opposite
# and inconsistent patterns.
rates[,y:=8L-.I]
rates[,color:=ifelse(code==7L,plum,blue)]
symbols[,color:=ifelse(code==7L,plum,blue)]
symbols[,line:=ifelse(active,color,"#8B9BA8")]
symbols[,fill:=ifelse(active,color,"white")]
labels <- data.table(x=c(-.48,-.28,-.08),y=8.02,label=c("K27me1\n↓","K36me3\n↓","K36me2\n↑"))
if (previous) {
  labels[,y:=7.94]
  labels[,label:=c("27me1 ↓","36me3 ↓","36me2 ↑")]
}
a <- ggplot(rates) +
  annotate("rect",xmin=-.59,xmax=1.29,ymin=6.57,ymax=7.43,fill="#F6EAF0") +
  annotate("segment",x=seq(0,1,.25),xend=seq(0,1,.25),y=-.5,yend=7.45,colour=pale,linewidth=.4) +
  geom_point(data=symbols,aes(x,y,fill=fill,colour=line),shape=21,size=3,stroke=.8) +
  geom_text(data=labels,aes(x,y,label=label),size=3,colour=ink,fontface="bold",lineheight=.9) +
  annotate("text",x=1.28,y=7.95,label="Down / total",hjust=1,colour=ink,size=3.2,fontface="bold") +
  geom_segment(aes(x=chr_low,xend=chr_high,y=y,yend=y,colour=color),linewidth=1.1,lineend="round") +
  geom_point(aes(rate,y,fill=color),shape=21,colour="white",size=3.4,stroke=.6) +
  geom_text(aes(1.27,y,label=paste(down,n,sep=" / "),colour=color),hjust=1,size=3.4) +
  scale_colour_identity()+scale_fill_identity() +
  scale_x_continuous(limits=c(-.60,1.30),breaks=seq(0,1,.25),labels=seq(0,100,25),expand=c(0,0)) +
  scale_y_continuous(limits=c(-.64,8.65),breaks=NULL,expand=c(0,0)) +
  labs(title="A   Adult nuclear RNA in 760 genes",
       subtitle="Filled circles indicate confirmation in both sets of marker libraries.",
       x="Genes with less RNA at FDR < 0.05 (%)",y=NULL) +
  style + theme(panel.grid=element_blank())

# 29re25.2  Show every reserved adult and early library ----
means <- unique(libraries[,.(stage,condition,adjusted_mean)])
means[,x:=2.7*(stage=="adult")+as.numeric(condition=="mut")]
b <- ggplot(libraries,aes(x,score)) +
  geom_segment(data=means,aes(x=x-.29,xend=x+.29,y=adjusted_mean,yend=adjusted_mean),
      inherit.aes=FALSE,linewidth=.8,colour=ink) +
  geom_point(aes(fill=condition),shape=21,colour="white",size=3.5,stroke=.6) +
  scale_fill_manual(values=c(ctrl=blue,mut=plum),guide="none") +
  scale_x_continuous(limits=c(-.56,4.26),breaks=c(0,1,2.7,3.7),
      labels=c("P11–12\ncontrol","P11–12\nmutant","Adult\ncontrol","Adult\nmutant")) +
  labs(title="B   RNA differences after matching",
       subtitle="Dots show individual libraries. Lines give adjusted means.",
       x=NULL,y="Mean log2 RNA, 44 genes minus 716 others") +
  style + theme(panel.grid.major.x=element_blank())

# 29re25.3  Display the arm estimates before comparing them ----
arm_intervals <- function(data,keys,captions,title,subtitle,axis,legend) {
  z <- copy(data)
  z[,y:=length(keys)-match(category,keys)+ifelse(group=="higher",.14,-.14)]
  ggplot(z,aes(estimate,y,colour=group)) +
    geom_hline(yintercept=c(.5,1.5),colour=pale,linewidth=.45) +
    geom_vline(xintercept=0,colour="#8B9BA8",linewidth=.5) +
    geom_errorbar(aes(xmin=low,xmax=high),orientation="y",width=0,linewidth=1) +
    geom_point(aes(fill=group),shape=21,colour="white",stroke=.55,size=3.4) +
    scale_colour_manual(values=c(higher=plum,comparison=blue),limits=c("higher","comparison"),labels=legend) +
    scale_fill_manual(values=c(higher=plum,comparison=blue),limits=c("higher","comparison"),labels=legend) +
    scale_y_continuous(limits=c(-.43,2.43),breaks=0:2,labels=rev(captions),expand=c(0,0)) +
    labs(title=title,subtitle=subtitle,x=axis,y=NULL) +
    style + theme(panel.grid=element_blank(),legend.margin=margin(0,0,5,0))
}
c_panel <- arm_intervals(positions,c("local","tss","interior"),c("Selected site","Gene start","Other interior"),
   "C   Adult H3K27me3 at three positions","Matched groups from A among 701 genes with complete positions.",
   "Mutant minus control, log2 density",c("All three (41)","Other genes (660)"))
d_panel <- arm_intervals(additional,c("early","adult","adult_minus_early"),c("P11–12","Adult",if (previous) "Age difference" else "Adult − P11–12"),
   "D   Adding the H3K36me2 criterion","Both groups lose H3K27me1 and H3K36me3.",
   "Mutant minus control, log2 RNA",c("Confirmed K36me2 rise","Other"))

figure <- (a+b)/(c_panel+d_panel) + plot_layout(heights=c(1.1,1)) +
  plot_annotation(title="Three intragenic histone changes identify genes with larger RNA losses",
      subtitle="Histone measurements define the groups at one active H2AK119ub gain per expressed gene.",
      caption=paste("Panel A shows 95% chromosome intervals. Panels C and D show 95% library intervals. Panel D pools 144 overlapping assignments.",
       "Of the 44 selected sites, 21 gained H3K27me3. All 44 remained below the earlier peak-level benchmark in mutants.",sep="\n"),
      theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(colour=ink,size=18,face="bold"),
             plot.subtitle=element_text(colour=quiet,size=12),plot.caption=element_text(colour=quiet,size=10,hjust=0),
             plot.margin=margin(16,22,15,22)))
ggsave(file.path(out,"three_marks.pdf"),figure,device=cairo_pdf,width=15.5,height=11.2,bg="white")
ggsave(file.path(out,"three_marks.png"),figure,width=15.5,height=11.2,dpi=150,bg="white")
cat("Saved both four-panel figures in",out,"\n")
